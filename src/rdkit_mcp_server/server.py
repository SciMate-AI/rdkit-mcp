from __future__ import annotations

import logging
import os
from pathlib import Path
from typing import Any, Literal

from mcp.server.fastmcp import FastMCP
from starlette.requests import Request
from starlette.responses import FileResponse, JSONResponse

from rdkit_mcp_server.chem3d import RDKIT_AVAILABLE, build_3d_payload

logger = logging.getLogger(__name__)
HOST = os.getenv("RDKIT_MCP_HOST", "127.0.0.1")
PORT = int(os.getenv("RDKIT_MCP_PORT", "8000"))
SSE_PATH = os.getenv("RDKIT_MCP_SSE_PATH", "/sse")
VIEWER_DIR = Path(os.getenv("RDKIT_MCP_VIEWER_DIR", "viewer_artifacts")).resolve()


def _parse_optional_int_env(var_name: str, default_value: int) -> int | None:
    raw_value = os.getenv(var_name)
    if raw_value is None:
        return default_value
    if raw_value.strip().lower() in {"none", "off", "false", "0"}:
        return None
    value = int(raw_value)
    if value < 0:
        raise ValueError(f"{var_name} must be >= 0, got: {value}")
    return value


def _normalize_public_host(host: str) -> str:
    # 0.0.0.0 / :: are bind addresses, not client-accessible addresses.
    if host in {"0.0.0.0", "::", ""}:
        return "127.0.0.1"
    return host


def _url_host(host: str) -> str:
    if ":" in host and not host.startswith("["):
        return f"[{host}]"
    return host


def build_default_viewer_base_url(host: str, port: int) -> str:
    return f"http://{_url_host(_normalize_public_host(host))}:{port}/viewer"


PUBLIC_HOST = os.getenv("RDKIT_MCP_PUBLIC_HOST", _normalize_public_host(HOST))
VIEWER_BASE_URL = os.getenv(
    "RDKIT_MCP_VIEWER_BASE_URL",
    build_default_viewer_base_url(PUBLIC_HOST, PORT),
)
VIEWER_MAX_FILES = _parse_optional_int_env("RDKIT_MCP_VIEWER_MAX_FILES", 500)
VIEWER_TTL_SECONDS = _parse_optional_int_env("RDKIT_MCP_VIEWER_TTL_SECONDS", 86400)
_VIEWER_MEDIA_TYPES = {
    ".html": "text/html; charset=utf-8",
    ".mol": "chemical/x-mdl-molfile",
    ".sdf": "chemical/x-mdl-sdfile",
}

mcp = FastMCP(
    "rdkit-3d-mcp",
    host=HOST,
    port=PORT,
    sse_path=SSE_PATH,
)


@mcp.tool(
    name="build_3d_structure",
    description=(
        "Generate a 3D structure from SMILES/InChI and return "
        "3D MolBlock plus a local HTML viewer URL."
    ),
)
def build_3d_structure(
    molecule_input: str,
    input_format: Literal["auto", "smiles", "inchi"] = "auto",
    include_hydrogens: bool = False,
    optimize_geometry: bool = True,
    random_seed: int = 61453,
    max_optimization_iters: int = 1000,
    render_style: Literal["ball_and_stick", "stick", "sphere"] = "ball_and_stick",
    show_surface: bool = False,
    surface_opacity: float = 0.35,
    show_atom_labels: bool = False,
    label_hydrogens: bool = False,
    label_font_size: int = 12,
    show_legend: bool = True,
    enable_hover_tooltips: bool = True,
    allow_export_png: bool = True,
) -> dict[str, Any]:
    try:
        result = build_3d_payload(
            molecule_input=molecule_input,
            input_format=input_format,
            include_hydrogens=include_hydrogens,
            optimize_geometry=optimize_geometry,
            random_seed=random_seed,
            max_optimization_iters=max_optimization_iters,
            render_style=render_style,
            show_surface=show_surface,
            surface_opacity=surface_opacity,
            show_atom_labels=show_atom_labels,
            label_hydrogens=label_hydrogens,
            label_font_size=label_font_size,
            show_legend=show_legend,
            enable_hover_tooltips=enable_hover_tooltips,
            allow_export_png=allow_export_png,
            viewer_dir=VIEWER_DIR,
            viewer_base_url=VIEWER_BASE_URL,
            viewer_max_files=VIEWER_MAX_FILES,
            viewer_ttl_seconds=VIEWER_TTL_SECONDS,
        )
        logger.info(
            "build_3d_structure success format=%s atoms=%s viewer=%s",
            result["input_format_resolved"],
            result["num_atoms"],
            result["viewer_id"],
        )
        return result
    except Exception:
        logger.exception("build_3d_structure failed")
        raise


@mcp.custom_route("/health", methods=["GET"])
async def health(_: Request) -> JSONResponse:
    if not RDKIT_AVAILABLE:
        return JSONResponse({"status": "degraded", "rdkit": "missing"}, status_code=503)
    return JSONResponse({"status": "ok", "rdkit": "available"})


@mcp.custom_route("/viewer/{filename:path}", methods=["GET"])
async def read_viewer_file(request: Request) -> JSONResponse | FileResponse:
    filename = str(request.path_params.get("filename", ""))
    requested_file = (VIEWER_DIR / filename).resolve(strict=False)
    if not requested_file.is_relative_to(VIEWER_DIR):
        return JSONResponse({"error": "invalid path"}, status_code=400)

    suffix = requested_file.suffix.lower()
    media_type = _VIEWER_MEDIA_TYPES.get(suffix)
    if media_type is None:
        return JSONResponse({"error": "file type not supported"}, status_code=404)
    if not requested_file.exists() or not requested_file.is_file():
        return JSONResponse({"error": "file not found"}, status_code=404)
    return FileResponse(str(requested_file), media_type=media_type)


def main() -> None:
    VIEWER_DIR.mkdir(parents=True, exist_ok=True)
    transport = os.getenv("RDKIT_MCP_TRANSPORT", "sse").strip().lower()
    allowed_transports = {"sse", "streamable-http", "stdio"}
    if transport not in allowed_transports:
        raise ValueError(
            "RDKIT_MCP_TRANSPORT must be one of: sse, streamable-http, stdio."
        )
    try:
        mcp.run(transport=transport)
    except KeyboardInterrupt:
        logger.info("Received interrupt signal, shutting down gracefully.")


if __name__ == "__main__":
    main()
