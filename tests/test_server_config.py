import asyncio
from pathlib import Path

import pytest
from starlette.requests import Request

from rdkit_mcp_server.server import build_default_viewer_base_url
from rdkit_mcp_server import server as server_module


def test_build_default_viewer_base_url_rewrites_unspecified_host() -> None:
    assert (
        build_default_viewer_base_url(host="0.0.0.0", port=8000)
        == "http://127.0.0.1:8000/viewer"
    )


def test_build_default_viewer_base_url_supports_ipv6() -> None:
    assert build_default_viewer_base_url(host="::1", port=8000) == "http://[::1]:8000/viewer"


def test_health_reports_ok_when_rdkit_available(monkeypatch) -> None:
    monkeypatch.setattr(server_module, "RDKIT_AVAILABLE", True)
    response = asyncio.run(server_module.health(None))
    assert response.status_code == 200


def test_health_reports_degraded_when_rdkit_missing(monkeypatch) -> None:
    monkeypatch.setattr(server_module, "RDKIT_AVAILABLE", False)
    response = asyncio.run(server_module.health(None))
    assert response.status_code == 503


def _build_request(filename: str) -> Request:
    return Request(
        {
            "type": "http",
            "http_version": "1.1",
            "method": "GET",
            "scheme": "http",
            "path": f"/viewer/{filename}",
            "raw_path": f"/viewer/{filename}".encode("utf-8"),
            "query_string": b"",
            "headers": [],
            "path_params": {"filename": filename},
            "client": ("127.0.0.1", 12345),
            "server": ("127.0.0.1", 8000),
        }
    )


def test_read_viewer_file_serves_supported_artifact(monkeypatch, tmp_path: Path) -> None:
    artifact = tmp_path / "a.mol"
    artifact.write_text("mol", encoding="utf-8")
    monkeypatch.setattr(server_module, "VIEWER_DIR", tmp_path.resolve())

    response = asyncio.run(server_module.read_viewer_file(_build_request("a.mol")))
    assert response.status_code == 200
    assert response.media_type == "chemical/x-mdl-molfile"


def test_read_viewer_file_rejects_path_traversal(monkeypatch, tmp_path: Path) -> None:
    monkeypatch.setattr(server_module, "VIEWER_DIR", tmp_path.resolve())

    response = asyncio.run(server_module.read_viewer_file(_build_request("../secret.mol")))
    assert response.status_code == 400


def test_main_uses_transport_from_env(monkeypatch, tmp_path: Path) -> None:
    monkeypatch.setattr(server_module, "VIEWER_DIR", tmp_path.resolve())
    monkeypatch.setenv("RDKIT_MCP_TRANSPORT", "streamable-http")
    captured: dict[str, str] = {}

    def fake_run(*, transport: str) -> None:
        captured["transport"] = transport

    monkeypatch.setattr(server_module.mcp, "run", fake_run)
    server_module.main()
    assert captured["transport"] == "streamable-http"


def test_main_rejects_invalid_transport(monkeypatch, tmp_path: Path) -> None:
    monkeypatch.setattr(server_module, "VIEWER_DIR", tmp_path.resolve())
    monkeypatch.setenv("RDKIT_MCP_TRANSPORT", "invalid")
    with pytest.raises(ValueError, match="RDKIT_MCP_TRANSPORT"):
        server_module.main()


def test_main_ignores_keyboard_interrupt_on_shutdown(monkeypatch, tmp_path: Path) -> None:
    monkeypatch.setattr(server_module, "VIEWER_DIR", tmp_path.resolve())
    monkeypatch.setenv("RDKIT_MCP_TRANSPORT", "streamable-http")

    def fake_run(*, transport: str) -> None:
        raise KeyboardInterrupt

    monkeypatch.setattr(server_module.mcp, "run", fake_run)
    server_module.main()
