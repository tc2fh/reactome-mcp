"""Offline tests for the reactome-mcp server.

Pure helpers are tested directly; tools are tested with `respx` intercepting
every outbound request and answering from `samples/` or inline bodies. No
network access is required.
"""

from __future__ import annotations

import json
from pathlib import Path

import httpx

from reactome_mcp import server as srv

SAMPLES = Path(__file__).resolve().parent.parent / "samples"


def load_sample(name: str):
    return json.loads((SAMPLES / name).read_text())


# --------------------------------------------------------------------------- #
# Pure helpers (no network)
# --------------------------------------------------------------------------- #


def test_strip_highlight():
    raw = '<span class="highlighting" >TP53</span> gene'
    assert srv._strip_highlight(raw) == "TP53 gene"
    assert srv._strip_highlight(None) is None
    assert srv._strip_highlight(42) == 42


def test_validate_stid():
    assert srv._validate_stid("R-HSA-69278") is None
    assert srv._validate_stid("R-HSA-69278.6") is None
    assert srv._validate_stid("69278") is None
    assert srv._validate_stid("P04637") is None
    assert srv._validate_stid("bad id with spaces") is not None
    assert srv._validate_stid("../etc/passwd") is not None
    assert srv._validate_stid("") is not None


def test_coerce_id_list():
    assert srv._coerce_id_list("TP53, EGFR\nBRCA1  MDM2") == ["TP53", "EGFR", "BRCA1", "MDM2"]
    assert srv._coerce_id_list(["TP53", "EGFR"]) == ["TP53", "EGFR"]
    assert srv._coerce_id_list(["TP53 EGFR", "BRCA1"]) == ["TP53", "EGFR", "BRCA1"]
    assert srv._coerce_id_list("") == []
    assert srv._coerce_id_list(None) == []


def test_err():
    e = srv._err("boom", status=404, extra_key="x")
    assert e["error"] == "boom"
    assert e["status"] == 404
    assert e["extra_key"] == "x"


def test_wrap_list():
    assert srv._wrap_list(["a", "b"], "items") == {"count": 2, "items": ["a", "b"]}
    assert srv._wrap_list({"error": "x"}, "items") == {"error": "x"}
    assert srv._wrap_list({"k": "v"}, "items") == {"items": {"k": "v"}}


def test_flatten_search_strips_and_trims():
    data = load_sample("search_tp53.json")
    out = srv._flatten_search(data, max_results=4)
    assert len(out["entries"]) == 4
    assert out["entriesCount"] > 0
    assert out["resultTypes"]
    for e in out["entries"]:
        assert "<span" not in (e.get("name") or "")
        assert "stId" in e


def test_trim_entry_small_passthrough():
    data = {"name": "small", "value": 1}
    assert srv._trim_entry(data, 50_000) == data


def test_trim_entry_large_omits_big_fields():
    data = {"name": "Cell Cycle", "big": list(range(20_000))}
    out = srv._trim_entry(data, 50_000)
    assert out["truncated"] is True
    assert "name" in out
    assert "big" in out["omittedFields"]
    assert "big" not in {k for k in out if k not in ("omittedFields",)}


def test_shape_analysis():
    data = load_sample("analysis_identifiers.json")
    out = srv._shape_analysis(data)
    assert out["token"]
    assert out["pathwaysFound"] == data["pathwaysFound"]
    assert out["pathways"]
    first = out["pathways"][0]
    assert {"stId", "name", "pValue", "fdr", "entitiesFound"} <= set(first)


# --------------------------------------------------------------------------- #
# ContentService tools (respx-mocked)
# --------------------------------------------------------------------------- #


async def test_search(ctx, respx_mock):
    respx_mock.get(srv.BASE_URL + srv.CONTENT + "/search/query").mock(
        return_value=httpx.Response(200, json=load_sample("search_tp53.json"))
    )
    out = await srv.search("TP53", ctx, rows=5)
    assert out["entries"]
    assert out["entriesCount"] > 0
    assert all("<span" not in (e["name"] or "") for e in out["entries"])


async def test_search_rejects_empty_query(ctx):
    out = await srv.search("   ", ctx)
    assert "error" in out


async def test_get_entry_ok(ctx, respx_mock):
    respx_mock.get(srv.BASE_URL + srv.CONTENT + "/data/query/R-HSA-69278").mock(
        return_value=httpx.Response(200, json=load_sample("query_R-HSA-69278.json"))
    )
    out = await srv.get_entry("R-HSA-69278", ctx)
    assert out["stId"] == "R-HSA-69278"
    assert out["displayName"] == "Cell Cycle, Mitotic"


async def test_get_entry_404(ctx, respx_mock):
    respx_mock.get(srv.BASE_URL + srv.CONTENT + "/data/query/R-HSA-000").mock(
        return_value=httpx.Response(404, text="not found")
    )
    out = await srv.get_entry("R-HSA-000", ctx)
    assert out["status"] == 404
    assert "error" in out


async def test_get_entry_invalid_id(ctx):
    out = await srv.get_entry("not a valid id", ctx)
    assert "error" in out


async def test_get_entry_attribute_scalar(ctx, respx_mock):
    respx_mock.get(srv.BASE_URL + srv.CONTENT + "/data/query/R-HSA-69278/displayName").mock(
        return_value=httpx.Response(200, text="Cell Cycle, Mitotic", headers={"content-type": "text/plain"})
    )
    out = await srv.get_entry("R-HSA-69278", ctx, attribute="displayName")
    assert out == {"stId": "R-HSA-69278", "attribute": "displayName", "value": "Cell Cycle, Mitotic"}


async def test_get_entries(ctx, respx_mock):
    respx_mock.post(srv.BASE_URL + srv.CONTENT + "/data/query/ids").mock(
        return_value=httpx.Response(200, json=[{"stId": "R-HSA-69278"}, {"stId": "R-HSA-69620"}])
    )
    out = await srv.get_entries("R-HSA-69278, R-HSA-69620", ctx)
    assert out["count"] == 2


async def test_get_entries_too_many(ctx):
    out = await srv.get_entries([f"R-HSA-{i}" for i in range(25)], ctx)
    assert "error" in out


async def test_list_species(ctx, respx_mock):
    respx_mock.get(srv.BASE_URL + srv.CONTENT + "/data/species/main").mock(
        return_value=httpx.Response(200, json=load_sample("species_main.json"))
    )
    out = await srv.list_species(ctx)
    assert out["count"] == 16
    assert any(s["displayName"] == "Homo sapiens" for s in out["species"])


async def test_find_pathways_for_entity(ctx, respx_mock):
    respx_mock.get(srv.BASE_URL + srv.CONTENT + "/data/pathways/low/entity/R-HSA-199420").mock(
        return_value=httpx.Response(200, json=load_sample("pathways_low_entity_R-HSA-199420.json"))
    )
    out = await srv.find_pathways_for_entity("R-HSA-199420", ctx, species="9606")
    assert out["count"] == 10
    assert all(p["schemaClass"] == "Pathway" for p in out["pathways"])


async def test_list_pathway_events(ctx, respx_mock):
    respx_mock.get(srv.BASE_URL + srv.CONTENT + "/data/pathway/R-HSA-69620/containedEvents").mock(
        return_value=httpx.Response(200, json=load_sample("containedEvents_R-HSA-69620.json"))
    )
    out = await srv.list_pathway_events("R-HSA-69620", ctx)
    assert out["count"] == 82


async def test_get_event_participants(ctx, respx_mock):
    respx_mock.get(srv.BASE_URL + srv.CONTENT + "/data/participants/R-HSA-69620").mock(
        return_value=httpx.Response(200, json=load_sample("participants_R-HSA-69620.json"))
    )
    out = await srv.get_event_participants("R-HSA-69620", ctx)
    assert out["count"] == 113


async def test_get_event_sbml_full(ctx, respx_mock):
    respx_mock.get(srv.BASE_URL + srv.CONTENT + "/exporter/event/R-HSA-1.sbml").mock(
        return_value=httpx.Response(200, text="<sbml/>", headers={"content-type": "application/sbml+xml"})
    )
    out = await srv.get_event_sbml("R-HSA-1", ctx)
    assert out["truncated"] is False
    assert out["content"] == "<sbml/>"
    assert out["format"] == "sbml"


async def test_get_event_sbml_truncation(ctx, respx_mock):
    big = "<sbml>" + ("X" * 60_000) + "</sbml>"
    respx_mock.get(srv.BASE_URL + srv.CONTENT + "/exporter/event/R-HSA-69620.sbml").mock(
        return_value=httpx.Response(200, text=big, headers={"content-type": "application/sbml+xml"})
    )
    out = await srv.get_event_sbml("R-HSA-69620", ctx, max_chars=10_000)
    assert out["truncated"] is True
    assert "content_head" in out and "content_tail" in out
    assert "download_export" in out["note"]


async def test_get_event_sbml_bad_format(ctx):
    out = await srv.get_event_sbml("R-HSA-69620", ctx, fmt="xml")
    assert "error" in out


async def test_download_export(ctx, respx_mock, tmp_path):
    payload = b"<sbml>downloaded</sbml>"
    respx_mock.get(srv.BASE_URL + srv.CONTENT + "/exporter/event/R-HSA-69620.sbml").mock(
        return_value=httpx.Response(200, content=payload)
    )
    path = await srv.download_export("R-HSA-69620", ctx, kind="event", ext="sbml", save_dir=str(tmp_path))
    assert not path.startswith("ERROR")
    assert Path(path).read_bytes() == payload


async def test_download_export_invalid_kind(ctx):
    out = await srv.download_export("R-HSA-69620", ctx, kind="bogus", ext="sbml")
    assert out.startswith("ERROR")


async def test_download_export_bad_ext_for_kind(ctx):
    out = await srv.download_export("R-HSA-69620", ctx, kind="event", ext="png")
    assert out.startswith("ERROR")


# --------------------------------------------------------------------------- #
# AnalysisService tools (respx-mocked)
# --------------------------------------------------------------------------- #


async def test_analyze_identifiers(ctx, respx_mock):
    respx_mock.post(srv.BASE_URL + srv.ANALYSIS + "/identifiers/projection").mock(
        return_value=httpx.Response(200, json=load_sample("analysis_identifiers.json"))
    )
    out = await srv.analyze_identifiers("TP53 EGFR BRCA1 MDM2 CDKN1A", ctx, page_size=5)
    assert out["token"]
    assert out["pathwaysFound"] == 270
    assert out["pathways"][0]["pValue"] is not None


async def test_analyze_identifiers_empty(ctx):
    out = await srv.analyze_identifiers("   ", ctx)
    assert "error" in out


async def test_get_analysis_results(ctx, respx_mock):
    respx_mock.get(srv.BASE_URL + srv.ANALYSIS + "/token/TESTTOKEN").mock(
        return_value=httpx.Response(200, json=load_sample("analysis_identifiers.json"))
    )
    out = await srv.get_analysis_results("TESTTOKEN", ctx)
    assert out["pathways"]
    assert out["pathwaysFound"] == 270


async def test_get_analysis_not_found(ctx, respx_mock):
    respx_mock.get(srv.BASE_URL + srv.ANALYSIS + "/token/TESTTOKEN/notFound").mock(
        return_value=httpx.Response(200, json=["FOO", "BAR"])
    )
    out = await srv.get_analysis_not_found("TESTTOKEN", ctx)
    assert out == {"count": 2, "notFound": ["FOO", "BAR"]}
