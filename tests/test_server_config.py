import asyncio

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
