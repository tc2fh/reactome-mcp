"""Shared pytest fixtures for the reactome-mcp test suite.

Tools are exercised offline: a real `httpx.AsyncClient` is created but every
request is intercepted by `respx` and answered from `samples/` (or inline
bodies). A `FakeContext` mimics the FastMCP `Context` just enough to hand the
client to a tool via `ctx.request_context.lifespan_context.client`.
"""

from __future__ import annotations

import json
from pathlib import Path

import httpx
import pytest_asyncio

from reactome_mcp import server as srv

SAMPLES = Path(__file__).resolve().parent.parent / "samples"


def load_sample(name: str):
    return json.loads((SAMPLES / name).read_text())


class _FakeLifespan:
    def __init__(self, client: httpx.AsyncClient) -> None:
        self.client = client


class _FakeRequestContext:
    def __init__(self, client: httpx.AsyncClient) -> None:
        self.lifespan_context = _FakeLifespan(client)


class FakeContext:
    """Minimal stand-in for mcp.server.fastmcp.Context."""

    def __init__(self, client: httpx.AsyncClient) -> None:
        self.request_context = _FakeRequestContext(client)


@pytest_asyncio.fixture
async def ctx():
    async with httpx.AsyncClient(
        base_url=srv.BASE_URL,
        headers={"Accept": "application/json"},
    ) as client:
        yield FakeContext(client)
