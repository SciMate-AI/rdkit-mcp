import os
import time
from pathlib import Path

import pytest

pytest.importorskip("rdkit")

from rdkit_mcp_server.chem3d import (
    _ELEMENT_COLORS,
    _build_legend_entries,
    build_3d_payload,
    parse_molecule_input,
)


def test_parse_smiles_input() -> None:
    mol, parsed_format = parse_molecule_input("CCO", input_format="smiles")
    assert mol is not None
    assert parsed_format == "smiles"


def test_parse_inchi_input() -> None:
    inchi = "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3"
    mol, parsed_format = parse_molecule_input(inchi, input_format="inchi")
    assert mol is not None
    assert parsed_format == "inchi"


def test_parse_auto_input_smiles() -> None:
    mol, parsed_format = parse_molecule_input("CCO", input_format="auto")
    assert mol is not None
    assert parsed_format == "smiles"


def test_parse_auto_input_inchi() -> None:
    inchi = "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3"
    mol, parsed_format = parse_molecule_input(inchi, input_format="auto")
    assert mol is not None
    assert parsed_format == "inchi"


def test_parse_rejects_empty_input() -> None:
    with pytest.raises(ValueError, match="cannot be empty"):
        parse_molecule_input("   ", input_format="auto")


def test_parse_rejects_invalid_smiles() -> None:
    with pytest.raises(ValueError, match="Unable to parse molecule as SMILES"):
        parse_molecule_input("not-a-smiles", input_format="smiles")


def test_element_palette_covers_common_medicinal_elements() -> None:
    required_symbols = {
        "Se",
        "Si",
        "B",
        "Mg",
        "Fe",
        "Zn",
        "Na",
        "K",
        "Pd",
        "Pt",
    }
    assert required_symbols.issubset(_ELEMENT_COLORS.keys())


@pytest.mark.parametrize(
    ("smiles", "symbol"),
    [
        ("C[Si](C)(C)C", "Si"),
        ("C[Se]C", "Se"),
        ("[Zn+2]", "Zn"),
    ],
)
def test_legend_entries_use_extended_palette(smiles: str, symbol: str) -> None:
    mol, _ = parse_molecule_input(smiles, input_format="smiles")
    legend = {entry["symbol"]: entry["color"] for entry in _build_legend_entries(mol)}
    assert legend[symbol] == _ELEMENT_COLORS[symbol]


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


def test_build_3d_payload_include_hydrogens_true_increases_atom_count(tmp_path: Path) -> None:
    without_h = build_3d_payload(
        molecule_input="CCO",
        input_format="smiles",
        include_hydrogens=False,
        viewer_dir=tmp_path,
        viewer_base_url="http://127.0.0.1:8000/viewer",
    )
    with_h = build_3d_payload(
        molecule_input="CCO",
        input_format="smiles",
        include_hydrogens=True,
        viewer_dir=tmp_path,
        viewer_base_url="http://127.0.0.1:8000/viewer",
    )
    assert int(with_h["num_atoms"]) > int(without_h["num_atoms"])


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


def test_build_3d_payload_viewer_cleanup_by_ttl(tmp_path: Path) -> None:
    stem = "legacy"
    old_html = tmp_path / f"{stem}.html"
    old_mol = tmp_path / f"{stem}.mol"
    old_sdf = tmp_path / f"{stem}.sdf"
    old_html.write_text("<html>old</html>", encoding="utf-8")
    old_mol.write_text("old", encoding="utf-8")
    old_sdf.write_text("old\n$$$$\n", encoding="utf-8")
    old_time = time.time() - 3600
    os.utime(old_html, (old_time, old_time))
    os.utime(old_mol, (old_time, old_time))
    os.utime(old_sdf, (old_time, old_time))

    build_3d_payload(
        molecule_input="CCO",
        input_format="smiles",
        viewer_dir=tmp_path,
        viewer_base_url="http://127.0.0.1:8000/viewer",
        viewer_max_files=None,
        viewer_ttl_seconds=10,
    )

    assert not old_html.exists()
    assert not old_mol.exists()
    assert not old_sdf.exists()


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


def test_build_3d_payload_escapes_download_href_attributes(tmp_path: Path) -> None:
    payload = build_3d_payload(
        molecule_input="CCO",
        input_format="smiles",
        viewer_dir=tmp_path,
        viewer_base_url='http://127.0.0.1:8000/viewer?x="><bad',
    )
    html_text = Path(payload["viewer_file_path"]).read_text(encoding="utf-8")
    assert '&quot;' in html_text
    assert '&lt;' in html_text
    assert 'href="http://127.0.0.1:8000/viewer?x="' not in html_text


def test_build_3d_payload_rejects_invalid_surface_opacity(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="surface_opacity"):
        build_3d_payload(
            molecule_input="CCO",
            input_format="smiles",
            viewer_dir=tmp_path,
            viewer_base_url="http://127.0.0.1:8000/viewer",
            surface_opacity=1.2,
        )


def test_build_3d_payload_rejects_invalid_label_font_size(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="label_font_size"):
        build_3d_payload(
            molecule_input="CCO",
            input_format="smiles",
            viewer_dir=tmp_path,
            viewer_base_url="http://127.0.0.1:8000/viewer",
            label_font_size=0,
        )
