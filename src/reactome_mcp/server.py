"""Reactome MCP server.

Wraps the Reactome REST APIs (https://reactome.org) so a Claude Code session
can search, inspect, traverse, export, and run pathway-enrichment analysis over
the Reactome knowledgebase without leaving the chat. Exposes its tools over MCP
stdio via FastMCP.

Two upstream services share the host https://reactome.org:
  * ContentService  (/ContentService/...)  -- search, lookup, hierarchy, export
  * AnalysisService (/AnalysisService/...)  -- gene/protein over-representation
"""

from __future__ import annotations

import json
import os
import re
from collections.abc import AsyncIterator
from contextlib import asynccontextmanager
from dataclasses import dataclass
from pathlib import Path
from typing import Any
from urllib.parse import quote, unquote

import httpx
from mcp.server.fastmcp import Context, FastMCP

BASE_URL = "https://reactome.org"
CONTENT = "/ContentService"
ANALYSIS = "/AnalysisService"
USER_AGENT = "reactome-mcp/0.1 (+https://github.com/anthropics/claude-code; FastMCP wrapper for Reactome)"
HTTP_TIMEOUT = 30.0

# Reactome stable ids look like "R-HSA-69278" (optionally ".6"); dbIds are
# numeric; reference accessions (UniProt, ChEBI, ...) are alphanumeric. This
# permissive pattern keeps path parameters free of slashes/spaces so they can
# never break out of the intended endpoint.
_STID_RE = re.compile(r"^[A-Za-z0-9._-]+$")
_ATTR_RE = re.compile(r"^[A-Za-z][A-Za-z0-9_]*$")
_HIGHLIGHT_RE = re.compile(r"</?span[^>]*>", re.IGNORECASE)


@dataclass
class AppContext:
    client: httpx.AsyncClient


@asynccontextmanager
async def lifespan(_server: FastMCP) -> AsyncIterator[AppContext]:
    async with httpx.AsyncClient(
        base_url=BASE_URL,
        timeout=HTTP_TIMEOUT,
        headers={"User-Agent": USER_AGENT, "Accept": "application/json"},
        follow_redirects=True,
    ) as client:
        yield AppContext(client=client)


mcp = FastMCP("reactome", lifespan=lifespan)


def _client(ctx: Context) -> httpx.AsyncClient:
    return ctx.request_context.lifespan_context.client


def _err(message: str, *, url: str | None = None, status: int | None = None, **extra) -> dict:
    out: dict = {"error": message}
    if url is not None:
        out["url"] = url
    if status is not None:
        out["status"] = status
    out.update(extra)
    return out


def _parse(resp: httpx.Response) -> Any:
    """Turn an httpx response into parsed JSON (dict or list) or an error dict.

    Reactome returns JSON objects for single entities, JSON arrays for list
    endpoints, plain text 404 bodies for unknown ids, and HTML when a path is
    wrong. Normalise all failure modes to a structured `{"error": ...}` dict so
    the LLM never has to reason about an exception.
    """
    if resp.status_code == 404:
        return _err("not found (404)", url=str(resp.request.url), status=404)
    if resp.status_code >= 400:
        return _err(
            f"HTTP {resp.status_code}",
            url=str(resp.request.url),
            status=resp.status_code,
            body=resp.text[:500],
        )
    ctype = resp.headers.get("content-type", "")
    if "html" in ctype.lower():
        return _err(
            "Reactome returned HTML instead of JSON (resource likely does not exist)",
            url=str(resp.url),
            status=resp.status_code,
        )
    if not resp.text.strip():
        return _err(
            "empty response (no data for this identifier)",
            url=str(resp.url),
            status=resp.status_code,
        )
    try:
        return resp.json()
    except ValueError:
        return _err(
            "response was not valid JSON",
            url=str(resp.url),
            status=resp.status_code,
            body=resp.text[:500],
        )


async def _get_json(client: httpx.AsyncClient, path: str, params: dict | None = None) -> Any:
    """GET a JSON endpoint, returning parsed JSON or a structured error dict."""
    try:
        resp = await client.get(path, params=params)
    except httpx.TimeoutException:
        return _err("request timed out", url=path)
    except httpx.HTTPError as exc:
        return _err(f"HTTP error: {exc!s}", url=path)
    return _parse(resp)


async def _post_text(
    client: httpx.AsyncClient,
    path: str,
    *,
    body: str,
    params: dict | None = None,
    content_type: str = "text/plain",
) -> Any:
    """POST a plain-text body (id list) and return parsed JSON or an error dict."""
    try:
        resp = await client.post(
            path,
            content=body.encode("utf-8"),
            params=params,
            headers={"Content-Type": content_type},
        )
    except httpx.TimeoutException:
        return _err("request timed out", url=path)
    except httpx.HTTPError as exc:
        return _err(f"HTTP error: {exc!s}", url=path)
    return _parse(resp)


def _is_err(data: Any) -> bool:
    return isinstance(data, dict) and "error" in data


def _validate_stid(stable_id: str) -> str | None:
    if not stable_id or not isinstance(stable_id, str) or not _STID_RE.match(stable_id):
        return (
            f"invalid identifier {stable_id!r}; expected a Reactome stable id like "
            "'R-HSA-69278', a numeric dbId, or a plain accession"
        )
    return None


def _strip_highlight(value: Any) -> Any:
    """Remove the `<span class="highlighting">...</span>` wrappers Reactome's
    Solr search injects around matched terms."""
    if isinstance(value, str):
        return _HIGHLIGHT_RE.sub("", value)
    return value


def _coerce_id_list(value: Any) -> list[str]:
    """Accept a list/tuple or a comma/whitespace/newline-separated string."""
    if value is None:
        return []
    if isinstance(value, str):
        parts = re.split(r"[,\s]+", value.strip())
    elif isinstance(value, (list, tuple)):
        parts: list[str] = []
        for v in value:
            parts.extend(re.split(r"[,\s]+", str(v).strip()))
    else:
        return []
    return [p for p in parts if p]


def _wrap_list(data: Any, key: str) -> Any:
    """Wrap a bare JSON array in `{count, <key>}`; pass errors/objects through."""
    if _is_err(data):
        return data
    if isinstance(data, list):
        return {"count": len(data), key: data}
    return {key: data}


def _flatten_search(data: Any, max_results: int) -> dict:
    """Collapse Reactome's clustered `results[] -> entries[]` search response
    into a single, highlight-stripped, client-side-trimmed entry list."""
    if not isinstance(data, dict):
        return {"entries": [], "entriesCount": 0, "resultTypes": []}
    groups = data.get("results")
    if groups is None:
        # Non-clustered shape: treat the whole body as one group.
        groups = [data]

    entries: list[dict] = []
    for group in groups:
        type_name = group.get("typeName")
        for e in group.get("entries", []) or []:
            entries.append(
                {
                    "stId": e.get("stId") or e.get("id"),
                    "name": _strip_highlight(e.get("name")),
                    "type": e.get("type") or type_name,
                    "exactType": e.get("exactType"),
                    "species": e.get("species"),
                    "referenceName": _strip_highlight(e.get("referenceName")),
                    "referenceIdentifier": e.get("referenceIdentifier"),
                    "compartmentNames": e.get("compartmentNames"),
                    "databaseName": e.get("databaseName"),
                    "isDisease": e.get("isDisease"),
                }
            )
    total = sum((g.get("entriesCount") or 0) for g in groups)
    if max_results < len(entries):
        entries = entries[:max_results]
    return {
        "entries": entries,
        "entriesCount": total,
        "resultTypes": [
            {"typeName": g.get("typeName"), "entriesCount": g.get("entriesCount")}
            for g in groups
        ],
    }


def _trim_entry(data: Any, max_chars: int) -> Any:
    """Size-guard a (potentially huge) entity record. Small payloads pass
    through unchanged; large ones keep scalar/small fields and replace big
    nested fields with a short summary so the chat is never flooded."""
    if _is_err(data):
        return data
    full = json.dumps(data, ensure_ascii=False)
    if len(full) <= max_chars:
        return data
    if not isinstance(data, dict):
        return {
            "truncated": True,
            "total_chars": len(full),
            "preview": full[:max_chars],
            "note": "Response too large; showing a JSON preview.",
        }

    trimmed: dict = {}
    omitted: dict = {}
    for key, value in data.items():
        if isinstance(value, (list, dict)) and len(json.dumps(value, ensure_ascii=False)) > 2000:
            if isinstance(value, list):
                omitted[key] = f"list[{len(value)}] omitted (too large)"
            else:
                omitted[key] = "object omitted (too large)"
        else:
            trimmed[key] = value
    trimmed["truncated"] = True
    trimmed["total_chars"] = len(full)
    trimmed["omittedFields"] = omitted
    trimmed["note"] = (
        f"Large nested fields were omitted to fit max_chars={max_chars}. "
        "Call get_entry(..., attribute='<field>') for a specific field, or "
        "download_export(...) for the full payload."
    )
    return trimmed


def _shape_analysis(data: Any) -> dict:
    """Flatten an AnalysisService result into a compact, ranked pathway list
    while preserving the token and the statistics (pValue/fdr/found/total)."""
    if _is_err(data):
        return data
    summary = data.get("summary", {}) or {}
    pathways: list[dict] = []
    for p in data.get("pathways", []) or []:
        ent = p.get("entities", {}) or {}
        rxn = p.get("reactions", {}) or {}
        sp = p.get("species", {}) or {}
        pathways.append(
            {
                "stId": p.get("stId"),
                "name": p.get("name"),
                "species": sp.get("name"),
                "entitiesFound": ent.get("found"),
                "entitiesTotal": ent.get("total"),
                "pValue": ent.get("pValue"),
                "fdr": ent.get("fdr"),
                "reactionsFound": rxn.get("found"),
                "reactionsTotal": rxn.get("total"),
                "inDisease": p.get("inDisease"),
            }
        )
    return {
        "token": summary.get("token"),
        "type": summary.get("type"),
        "projection": summary.get("projection"),
        "pathwaysFound": data.get("pathwaysFound"),
        "identifiersNotFound": data.get("identifiersNotFound"),
        "pathways": pathways,
        "resourceSummary": data.get("resourceSummary"),
        "speciesSummary": data.get("speciesSummary"),
        "warnings": data.get("warnings"),
    }


# --------------------------------------------------------------------------- #
# ContentService: search & lookup
# --------------------------------------------------------------------------- #


@mcp.tool()
async def search(
    query: str,
    ctx: Context,
    species: str | None = None,
    types: str | None = None,
    rows: int = 10,
    start: int = 0,
    cluster: bool = True,
) -> dict:
    """Free-text search across the Reactome knowledgebase (Solr-backed).

    Matches pathways, reactions, physical entities, and reference molecules by
    name, synonym, identifier, and cross-reference.

    Args:
        query: Search text (e.g. "TP53", "glycolysis", "apoptosis").
        species: Optional species filter, e.g. "Homo sapiens".
        types: Optional comma-separated type filter, e.g. "Pathway,Reaction"
            or "Protein".
        rows: Max entries to return per type group (1-100).
        start: Zero-based offset into the result set for pagination.
        cluster: Group hits by type (recommended; keeps the response compact).

    Returns:
        Dict with `entries` (flattened `{stId, name, type, exactType, species,
        referenceIdentifier, compartmentNames, databaseName, ...}` with HTML
        highlight markup stripped), `entriesCount` (total matches), and
        `resultTypes` (per-type match counts).
    """
    if not query or not query.strip():
        return _err("query must be a non-empty string")
    if rows < 1:
        return _err("rows must be >= 1")
    if start < 0:
        return _err("start must be >= 0")

    params: dict = {
        "query": query,
        "cluster": str(cluster).lower(),
        "rows": rows,
        "start": start,
    }
    if species:
        params["species"] = species
    if types:
        params["types"] = types

    data = await _get_json(_client(ctx), f"{CONTENT}/search/query", params=params)
    if _is_err(data):
        return data
    return _flatten_search(data, rows)


@mcp.tool()
async def get_entry(
    stable_id: str,
    ctx: Context,
    enhanced: bool = False,
    attribute: str | None = None,
    max_chars: int = 50_000,
) -> dict:
    """Fetch the full record for any Reactome object by identifier.

    Works for pathways, reactions, physical entities, complexes, regulators,
    etc. Use `attribute` to retrieve a single field cheaply, or `enhanced` to
    include indirect references.

    Args:
        stable_id: Reactome stable id (e.g. "R-HSA-69278") or numeric dbId.
        enhanced: If True, query the `/data/query/enhanced/{id}` variant.
        attribute: If set, fetch only this attribute (e.g. "displayName",
            "speciesName", "stIdVersion").
        max_chars: Size guard. If the JSON exceeds this, large nested fields
            are replaced with a summary (default 50000).

    Returns:
        The object's JSON record (name, displayName, schemaClass, definition,
        species, compartments, literatureReferences, etc.), size-guarded; or
        `{stId, attribute, value}` when `attribute` is given.
    """
    if msg := _validate_stid(stable_id):
        return _err(msg)
    client = _client(ctx)

    if attribute:
        if not _ATTR_RE.match(attribute):
            return _err(f"invalid attribute {attribute!r}")
        try:
            resp = await client.get(f"{CONTENT}/data/query/{stable_id}/{attribute}")
        except httpx.TimeoutException:
            return _err("request timed out")
        except httpx.HTTPError as exc:
            return _err(f"HTTP error: {exc!s}")
        parsed = _parse(resp)
        if _is_err(parsed):
            # The attribute may be a bare scalar (plain text), not JSON.
            if resp.status_code < 400 and resp.text.strip():
                return {"stId": stable_id, "attribute": attribute, "value": resp.text.strip()}
            return parsed
        return {"stId": stable_id, "attribute": attribute, "value": parsed}

    path = f"{CONTENT}/data/query/enhanced/{stable_id}" if enhanced else f"{CONTENT}/data/query/{stable_id}"
    data = await _get_json(client, path)
    return _trim_entry(data, max_chars)


@mcp.tool()
async def get_entries(stable_ids: list[str] | str, ctx: Context) -> dict:
    """Batch-fetch records for several identifiers in one call (max 20).

    Args:
        stable_ids: A list of identifiers, or a comma/whitespace-separated
            string (e.g. "R-HSA-69278, R-HSA-69620").

    Returns:
        Dict `{count, entries}` where `entries` is the list of matched records.
    """
    ids = _coerce_id_list(stable_ids)
    if not ids:
        return _err("stable_ids must be a non-empty list or comma-separated string")
    if len(ids) > 20:
        return _err("get_entries accepts at most 20 ids per call")
    data = await _post_text(_client(ctx), f"{CONTENT}/data/query/ids", body=",".join(ids))
    return _wrap_list(data, "entries")


# --------------------------------------------------------------------------- #
# ContentService: pathway hierarchy & participants
# --------------------------------------------------------------------------- #


@mcp.tool()
async def list_top_level_pathways(species: str, ctx: Context) -> dict:
    """List the top-level pathways for a species (the browser's entry points).

    Args:
        species: Species name ("Homo sapiens") or NCBI taxId ("9606").

    Returns:
        Dict `{count, pathways}` of top-level Pathway records.
    """
    if not species or not str(species).strip():
        return _err("species must be provided, e.g. 'Homo sapiens' or '9606'")
    ident = quote(str(species), safe="")
    data = await _get_json(_client(ctx), f"{CONTENT}/data/pathways/top/{ident}")
    return _wrap_list(data, "pathways")


@mcp.tool()
async def list_pathway_events(stable_id: str, ctx: Context) -> dict:
    """List every event (sub-pathway and reaction) contained in a pathway.

    Recurses the full sub-tree, so the result is the flattened set of events
    beneath the given pathway.

    Args:
        stable_id: Pathway stable id, e.g. "R-HSA-69278".

    Returns:
        Dict `{count, events}` of Event records (Pathways + ReactionLikeEvents).
    """
    if msg := _validate_stid(stable_id):
        return _err(msg)
    data = await _get_json(_client(ctx), f"{CONTENT}/data/pathway/{stable_id}/containedEvents")
    return _wrap_list(data, "events")


@mcp.tool()
async def get_event_ancestors(stable_id: str, ctx: Context) -> dict:
    """Retrieve all paths from an event up to its top-level pathway(s).

    Useful for building breadcrumbs / locating where a reaction sits.

    Args:
        stable_id: Event (pathway or reaction) stable id, e.g. "R-HSA-69620".

    Returns:
        Dict `{count, ancestors}` where each ancestor is an ordered path of
        events from the queried event to a top-level pathway.
    """
    if msg := _validate_stid(stable_id):
        return _err(msg)
    data = await _get_json(_client(ctx), f"{CONTENT}/data/event/{stable_id}/ancestors")
    return _wrap_list(data, "ancestors")


@mcp.tool()
async def get_event_participants(stable_id: str, ctx: Context) -> dict:
    """List the physical entities that participate in a reaction or pathway.

    Args:
        stable_id: Event stable id, e.g. "R-HSA-69620".

    Returns:
        Dict `{count, participants}` grouping each participating PhysicalEntity
        with its ReferenceEntities (UniProt/ChEBI/etc. cross-references).
    """
    if msg := _validate_stid(stable_id):
        return _err(msg)
    data = await _get_json(_client(ctx), f"{CONTENT}/data/participants/{stable_id}")
    return _wrap_list(data, "participants")


@mcp.tool()
async def find_pathways_for_entity(
    stable_id: str,
    ctx: Context,
    species: str | None = None,
    all_forms: bool = False,
) -> dict:
    """Find the lower-level pathways that contain a given physical entity.

    The inverse of `list_pathway_events`: given a molecule/complex, which
    pathways involve it?

    Args:
        stable_id: PhysicalEntity stable id, e.g. "R-HSA-199420".
        species: Optional species name/taxId filter.
        all_forms: If True, also match every other form of the entity (e.g.
            phosphorylated/cleaved variants sharing a ReferenceEntity).

    Returns:
        Dict `{count, pathways}` of Pathway records that contain the entity.
    """
    if msg := _validate_stid(stable_id):
        return _err(msg)
    path = f"{CONTENT}/data/pathways/low/entity/{stable_id}"
    if all_forms:
        path += "/allForms"
    params = {"species": species} if species else None
    data = await _get_json(_client(ctx), path, params=params)
    return _wrap_list(data, "pathways")


# --------------------------------------------------------------------------- #
# ContentService: entities, interactors, reference data
# --------------------------------------------------------------------------- #


@mcp.tool()
async def get_complex_subunits(
    stable_id: str,
    ctx: Context,
    exclude_structures: bool = False,
) -> dict:
    """List the subunits that constitute a complex (recursively).

    Args:
        stable_id: Complex stable id, e.g. "R-HSA-83538".
        exclude_structures: If True, omit structural sub-complexes.

    Returns:
        Dict `{count, subunits}` of the constituent PhysicalEntities.
    """
    if msg := _validate_stid(stable_id):
        return _err(msg)
    params = {"excludeStructures": "true"} if exclude_structures else None
    data = await _get_json(_client(ctx), f"{CONTENT}/data/complex/{stable_id}/subunits", params=params)
    return _wrap_list(data, "subunits")


@mcp.tool()
async def get_interactors(
    accession: str,
    ctx: Context,
    page: int = -1,
    page_size: int = -1,
) -> dict:
    """Fetch curated protein-protein interactors for an accession (IntAct).

    Args:
        accession: A UniProt/ChEBI accession, e.g. "P04637".
        page: 1-based page number; -1 (default) returns all.
        page_size: Page size; -1 (default) returns all.

    Returns:
        The interactor summary object, including the list of interacting
        accessions and their interaction scores.
    """
    if msg := _validate_stid(accession):
        return _err(msg)
    params: dict = {}
    if page >= 0:
        params["page"] = page
    if page_size >= 0:
        params["pageSize"] = page_size
    data = await _get_json(
        _client(ctx),
        f"{CONTENT}/interactors/static/molecule/{accession}/details",
        params=params or None,
    )
    if _is_err(data):
        return data
    return data if isinstance(data, dict) else {"interactors": data}


@mcp.tool()
async def list_species(ctx: Context, main_only: bool = True) -> dict:
    """List the species annotated in Reactome.

    Args:
        main_only: If True (default), return only the main curated species;
            otherwise return every species including computational inferences.

    Returns:
        Dict `{count, species}` of Species records (name, taxId, abbreviation).
    """
    sub = "main" if main_only else "all"
    data = await _get_json(_client(ctx), f"{CONTENT}/data/species/{sub}")
    return _wrap_list(data, "species")


@mcp.tool()
async def list_diseases(ctx: Context) -> dict:
    """List the diseases annotated in Reactome.

    Returns:
        Dict `{count, diseases}` of Disease records (Disease Ontology terms).
    """
    data = await _get_json(_client(ctx), f"{CONTENT}/data/diseases")
    return _wrap_list(data, "diseases")


# --------------------------------------------------------------------------- #
# ContentService: exporters
# --------------------------------------------------------------------------- #


@mcp.tool()
async def get_event_sbml(
    stable_id: str,
    ctx: Context,
    fmt: str = "sbml",
    max_chars: int = 50_000,
) -> dict:
    """Export a pathway/reaction to SBML or SBGN, inline with size guarding.

    SBML connects Reactome straight into systems-biology tooling (and the
    BioModels workflow). Large exports are head/tail truncated with a pointer
    to `download_export` so multi-MB XML never floods the chat.

    Args:
        stable_id: Event stable id, e.g. "R-HSA-69620".
        fmt: "sbml" (default) or "sbgn".
        max_chars: Max characters to return inline (default 50000).

    Returns:
        Dict with `stId`, `format`, `mimeType`, `total_chars`, `truncated`, and
        either `content` (full text) or `content_head` + `content_tail` +
        `note` when truncated.
    """
    if msg := _validate_stid(stable_id):
        return _err(msg)
    fmt = fmt.lower()
    if fmt not in {"sbml", "sbgn"}:
        return _err("fmt must be 'sbml' or 'sbgn'")
    if max_chars < 1000:
        return _err("max_chars must be >= 1000")

    url = f"{CONTENT}/exporter/event/{stable_id}.{fmt}"
    try:
        resp = await _client(ctx).get(url)
    except httpx.TimeoutException:
        return _err(f"{fmt} export timed out", stable_id=stable_id)
    except httpx.HTTPError as exc:
        return _err(f"HTTP error: {exc!s}", stable_id=stable_id)

    if resp.status_code == 404:
        return _err("not found (404)", url=str(resp.request.url), status=404)
    if resp.status_code >= 400:
        return _err(
            f"HTTP {resp.status_code}",
            status=resp.status_code,
            url=str(resp.request.url),
            body=resp.text[:500],
        )

    text = resp.text
    total = len(text)
    mime = resp.headers.get("content-type", "")
    if total <= max_chars:
        return {
            "stId": stable_id,
            "format": fmt,
            "mimeType": mime,
            "total_chars": total,
            "truncated": False,
            "content": text,
        }

    head_n = max_chars // 2
    tail_n = max_chars - head_n
    return {
        "stId": stable_id,
        "format": fmt,
        "mimeType": mime,
        "total_chars": total,
        "truncated": True,
        "content_head": text[:head_n],
        "content_tail": text[-tail_n:],
        "note": (
            f"{fmt.upper()} is {total} chars, exceeding max_chars={max_chars}. "
            f"Showing the first {head_n} and last {tail_n} characters. "
            f"Call download_export(stable_id={stable_id!r}, kind='event', "
            f"ext={fmt!r}) to save the full file locally."
        ),
    }


# kind -> allowed file extensions for download_export
_EXPORT_KINDS: dict[str, set[str]] = {
    "event": {"sbml", "sbgn"},
    "diagram": {"png", "jpg", "jpeg", "gif", "svg"},
    "document": {"pdf"},
    "reaction": {"png", "jpg", "jpeg", "gif", "svg"},
    "fireworks": {"png", "jpg", "jpeg", "gif", "svg"},
}


@mcp.tool()
async def download_export(
    stable_id: str,
    ctx: Context,
    kind: str = "event",
    ext: str = "sbml",
    save_dir: str = "./reactome_downloads",
) -> str:
    """Stream a Reactome export to local disk and return the absolute path.

    Use this for any non-trivial payload (full SBML/SBGN, PDF documents, large
    diagram images) instead of pulling it into the chat.

    Args:
        stable_id: Event/diagram/reaction stable id; for `kind="fireworks"` a
            species name or taxId.
        kind: One of "event" (sbml/sbgn), "diagram" (png/jpg/gif/svg),
            "document" (pdf), "reaction" (png/jpg/gif/svg), or "fireworks"
            (png/jpg/gif/svg, species-level overview).
        ext: File extension valid for the chosen `kind`.
        save_dir: Local directory to save into; created if absent.

    Returns:
        Absolute path to the saved file, or a string starting with "ERROR:".
    """
    kind = kind.lower()
    ext = ext.lower().lstrip(".")
    if kind not in _EXPORT_KINDS:
        return f"ERROR: invalid kind {kind!r}; expected one of {sorted(_EXPORT_KINDS)}"
    if ext not in _EXPORT_KINDS[kind]:
        return f"ERROR: ext {ext!r} not valid for kind {kind!r}; expected one of {sorted(_EXPORT_KINDS[kind])}"

    if kind == "fireworks":
        if not stable_id or not str(stable_id).strip():
            return "ERROR: fireworks requires a species name or taxId"
        ident = quote(str(stable_id), safe="")
        stem = re.sub(r"[^A-Za-z0-9._-]+", "_", str(stable_id).strip())
    else:
        if msg := _validate_stid(stable_id):
            return f"ERROR: {msg}"
        ident = stable_id
        stem = stable_id

    if kind == "event":
        rel = f"{CONTENT}/exporter/event/{ident}.{ext}"
    elif kind == "diagram":
        rel = f"{CONTENT}/exporter/diagram/{ident}.{ext}"
    elif kind == "document":
        rel = f"{CONTENT}/exporter/document/event/{ident}.pdf"
    elif kind == "reaction":
        rel = f"{CONTENT}/exporter/reaction/{ident}.{ext}"
    else:  # fireworks
        rel = f"{CONTENT}/exporter/fireworks/{ident}.{ext}"

    target_dir = Path(os.path.expanduser(save_dir)).resolve()
    target_dir.mkdir(parents=True, exist_ok=True)
    target_path = target_dir / f"{stem}.{ext}"

    client = _client(ctx)
    try:
        async with client.stream("GET", rel) as resp:
            if resp.status_code == 404:
                return f"ERROR: not found (404): {rel}"
            if resp.status_code >= 400:
                body = (await resp.aread()).decode(errors="replace")[:500]
                return f"ERROR: HTTP {resp.status_code} fetching {rel}: {body}"
            with target_path.open("wb") as fh:
                async for chunk in resp.aiter_bytes():
                    fh.write(chunk)
    except httpx.TimeoutException:
        return f"ERROR: download timed out for {rel}"
    except httpx.HTTPError as exc:
        return f"ERROR: HTTP error downloading {rel}: {exc!s}"
    except OSError as exc:
        return f"ERROR: could not write to {target_path}: {exc!s}"

    return str(target_path)


# --------------------------------------------------------------------------- #
# AnalysisService: pathway over-representation / enrichment
# --------------------------------------------------------------------------- #


@mcp.tool()
async def analyze_identifiers(
    identifiers: list[str] | str,
    ctx: Context,
    projection: bool = True,
    species: str | None = None,
    sort_by: str = "ENTITIES_PVALUE",
    p_value: float = 1.0,
    page_size: int = 20,
    page: int = 1,
    include_interactors: bool = False,
) -> dict:
    """Run pathway over-representation analysis on a gene/protein list.

    Submits identifiers (gene symbols, UniProt/ENSEMBL accessions, etc.) to the
    Reactome AnalysisService and returns the most enriched pathways with their
    statistics. Reuse the returned `token` with `get_analysis_results` to
    page/sort/filter without re-submitting.

    Args:
        identifiers: A list, or whitespace/comma-separated string, of
            identifiers (e.g. "TP53 EGFR BRCA1 MDM2 CDKN1A").
        projection: If True (default), project non-human identifiers onto human
            pathways (uses `/identifiers/projection`).
        species: Optional species filter for the results.
        sort_by: One of ENTITIES_PVALUE, ENTITIES_FDR, ENTITIES_RATIO, etc.
        p_value: Keep pathways with entity p-value <= this (default 1.0 = all).
        page_size: Pathways per page (default 20).
        page: 1-based page number.
        include_interactors: Expand the analysis with IntAct interactors.

    Returns:
        Dict with `token`, `pathwaysFound`, `identifiersNotFound`, and
        `pathways` (each `{stId, name, species, entitiesFound, entitiesTotal,
        pValue, fdr, reactionsFound, reactionsTotal}`), plus resource/species
        summaries and any `warnings`.
    """
    ids = _coerce_id_list(identifiers)
    if not ids:
        return _err("identifiers must be a non-empty list or whitespace/comma-separated string")

    path = f"{ANALYSIS}/identifiers/projection" if projection else f"{ANALYSIS}/identifiers/"
    params: dict = {
        "pageSize": page_size,
        "page": page,
        "sortBy": sort_by,
        "order": "ASC",
        "pValue": p_value,
        "includeInteractors": str(include_interactors).lower(),
    }
    if species:
        params["species"] = species

    data = await _post_text(_client(ctx), path, body="\n".join(ids), params=params)
    return _shape_analysis(data)


@mcp.tool()
async def get_analysis_results(
    token: str,
    ctx: Context,
    species: str | None = None,
    sort_by: str = "ENTITIES_PVALUE",
    p_value: float = 1.0,
    page: int = 1,
    page_size: int = 20,
    resource: str = "TOTAL",
) -> dict:
    """Retrieve (page/sort/filter) the results of a prior analysis by token.

    Args:
        token: The `token` returned by `analyze_identifiers`.
        species: Optional species filter.
        sort_by: Sort key (e.g. ENTITIES_PVALUE, ENTITIES_FDR).
        p_value: Keep pathways with entity p-value <= this.
        page: 1-based page number.
        page_size: Pathways per page.
        resource: Identifier resource to score against (default "TOTAL").

    Returns:
        Same shape as `analyze_identifiers`.
    """
    if not token or not str(token).strip():
        return _err("token must be provided (from analyze_identifiers)")
    tok = unquote(str(token).strip())
    params: dict = {
        "sortBy": sort_by,
        "order": "ASC",
        "pValue": p_value,
        "page": page,
        "pageSize": page_size,
        "resource": resource,
    }
    if species:
        params["species"] = species
    data = await _get_json(_client(ctx), f"{ANALYSIS}/token/{tok}", params=params)
    return _shape_analysis(data)


@mcp.tool()
async def get_analysis_not_found(
    token: str,
    ctx: Context,
    page: int = 0,
    page_size: int = 40,
) -> dict:
    """List the submitted identifiers that did not map to any Reactome entity.

    Args:
        token: The `token` returned by `analyze_identifiers`.
        page: Zero-based page number.
        page_size: Identifiers per page.

    Returns:
        Dict `{count, notFound}` of the unmapped identifiers.
    """
    if not token or not str(token).strip():
        return _err("token must be provided (from analyze_identifiers)")
    tok = unquote(str(token).strip())
    data = await _get_json(
        _client(ctx),
        f"{ANALYSIS}/token/{tok}/notFound",
        params={"page": page, "pageSize": page_size},
    )
    if _is_err(data):
        return data
    return _wrap_list(data, "notFound")


def main() -> None:
    """Run the Reactome MCP server over stdio."""
    mcp.run(transport="stdio")


if __name__ == "__main__":
    main()
