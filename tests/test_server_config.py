from rdkit_mcp_server.server import build_default_viewer_base_url


def test_build_default_viewer_base_url_rewrites_unspecified_host() -> None:
    assert (
        build_default_viewer_base_url(host="0.0.0.0", port=8000)
        == "http://127.0.0.1:8000/viewer"
    )


def test_build_default_viewer_base_url_supports_ipv6() -> None:
    assert build_default_viewer_base_url(host="::1", port=8000) == "http://[::1]:8000/viewer"

