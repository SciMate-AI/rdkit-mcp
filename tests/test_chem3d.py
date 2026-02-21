from pathlib import Path

import pytest

pytest.importorskip("rdkit")

from rdkit_mcp_server.chem3d import build_3d_payload, parse_molecule_input


def test_parse_smiles_input() -> None:
    mol, parsed_format = parse_molecule_input("CCO", input_format="smiles")
    assert mol is not None
    assert parsed_format == "smiles"


def test_parse_inchi_input() -> None:
    inchi = "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3"
    mol, parsed_format = parse_molecule_input(inchi, input_format="inchi")
    assert mol is not None
    assert parsed_format == "inchi"


def test_build_3d_payload_and_viewer_file(tmp_path: Path) -> None:
    payload = build_3d_payload(
        molecule_input="CCO",
        input_format="smiles",
        viewer_dir=tmp_path,
        viewer_base_url="http://127.0.0.1:8000/viewer",
    )

    assert payload["input_format_resolved"] == "smiles"
    assert payload["viewer_url"].startswith("http://127.0.0.1:8000/viewer/")
    assert "V2000" in payload["mol_block_3d"]
    assert payload["num_atoms"] > 0

    viewer_file = Path(payload["viewer_file_path"])
    assert viewer_file.exists()
    html_text = viewer_file.read_text(encoding="utf-8")
    assert "3Dmol" in html_text
    assert "createViewer" in html_text


def test_build_3d_payload_includes_mol_sdf_download_artifacts(tmp_path: Path) -> None:
    payload = build_3d_payload(
        molecule_input="CCO",
        input_format="smiles",
        viewer_dir=tmp_path,
        viewer_base_url="http://127.0.0.1:8000/viewer",
    )

    viewer_id = str(payload["viewer_id"])
    mol_file = tmp_path / f"{viewer_id}.mol"
    sdf_file = tmp_path / f"{viewer_id}.sdf"

    assert mol_file.exists()
    assert sdf_file.exists()
    assert mol_file.read_text(encoding="utf-8") == str(payload["mol_block_3d"])
    assert "$$$$" in sdf_file.read_text(encoding="utf-8")

    assert payload["mol_download_url"] == f"http://127.0.0.1:8000/viewer/{viewer_id}.mol"
    assert payload["sdf_download_url"] == f"http://127.0.0.1:8000/viewer/{viewer_id}.sdf"

    html_text = Path(payload["viewer_file_path"]).read_text(encoding="utf-8")
    assert 'id="download-mol"' in html_text
    assert 'id="download-sdf"' in html_text
    assert f'href="{payload["mol_download_url"]}"' in html_text
    assert f'href="{payload["sdf_download_url"]}"' in html_text


def test_build_3d_payload_viewer_cleanup_by_file_count(tmp_path: Path) -> None:
    for _ in range(3):
        build_3d_payload(
            molecule_input="CCO",
            input_format="smiles",
            viewer_dir=tmp_path,
            viewer_base_url="http://127.0.0.1:8000/viewer",
            viewer_max_files=2,
            viewer_ttl_seconds=None,
        )

    html_files = list(tmp_path.glob("*.html"))
    assert len(html_files) <= 2
    assert len(list(tmp_path.glob("*.mol"))) <= 2
    assert len(list(tmp_path.glob("*.sdf"))) <= 2


def test_build_3d_payload_with_labels_and_legend(tmp_path: Path) -> None:
    payload = build_3d_payload(
        molecule_input="CCO",
        input_format="smiles",
        viewer_dir=tmp_path,
        viewer_base_url="http://127.0.0.1:8000/viewer",
        render_style="sphere",
        show_surface=True,
        surface_opacity=0.5,
        show_atom_labels=True,
        show_legend=True,
        enable_hover_tooltips=True,
        allow_export_png=True,
    )

    html_text = Path(payload["viewer_file_path"]).read_text(encoding="utf-8")
    assert "representation-select" in html_text
    assert "SurfaceType.VDW" in html_text
    assert "setHoverable" in html_text
    assert "download-png" in html_text
    assert "addLabel" in html_text
    assert "Legend" in html_text
    assert "C" in html_text
    assert "O" in html_text


def test_build_3d_payload_includes_measurement_controls(tmp_path: Path) -> None:
    payload = build_3d_payload(
        molecule_input="CCO",
        input_format="smiles",
        viewer_dir=tmp_path,
        viewer_base_url="http://127.0.0.1:8000/viewer",
    )

    html_text = Path(payload["viewer_file_path"]).read_text(encoding="utf-8")
    assert 'id="measurement-distance"' in html_text
    assert 'id="measurement-angle"' in html_text
    assert 'id="measurement-dihedral"' in html_text
    assert 'id="measurement-clear"' in html_text
    assert 'id="panel-toggle"' in html_text
    assert "Hide Panel" in html_text
    assert "setClickable" in html_text
    assert "measurementState" in html_text
    assert "setPanelVisibility" in html_text


def test_build_3d_payload_rejects_invalid_surface_opacity(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="surface_opacity"):
        build_3d_payload(
            molecule_input="CCO",
            input_format="smiles",
            viewer_dir=tmp_path,
            viewer_base_url="http://127.0.0.1:8000/viewer",
            surface_opacity=1.2,
        )
