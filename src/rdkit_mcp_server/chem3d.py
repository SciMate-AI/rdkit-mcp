from __future__ import annotations

import contextlib
import html
import json
import logging
import time
import uuid
from pathlib import Path
from typing import Literal

try:
    import fcntl  # type: ignore[attr-defined]
except ImportError:  # pragma: no cover
    fcntl = None  # type: ignore[assignment]

try:
    from rdkit import Chem
    from rdkit.Chem import AllChem, Descriptors, rdMolDescriptors
    from rdkit.Chem import inchi as ChemInchi

    RDKIT_AVAILABLE = True
except ImportError:  # pragma: no cover
    Chem = None  # type: ignore[assignment]
    AllChem = None  # type: ignore[assignment]
    Descriptors = None  # type: ignore[assignment]
    rdMolDescriptors = None  # type: ignore[assignment]
    ChemInchi = None  # type: ignore[assignment]
    RDKIT_AVAILABLE = False


InputFormat = Literal["auto", "smiles", "inchi"]
RenderStyle = Literal["ball_and_stick", "stick", "sphere"]
_VIEWER_JS_URL = "https://3Dmol.csb.pitt.edu/build/3Dmol-min.js"
logger = logging.getLogger(__name__)
_ELEMENT_COLORS = {
    "H": "#FFFFFF",
    "Li": "#CC80FF",
    "B": "#FFB5B5",
    "C": "#909090",
    "N": "#3050F8",
    "O": "#FF0D0D",
    "F": "#90E050",
    "Na": "#AB5CF2",
    "Mg": "#8AFF00",
    "Al": "#BFA6A6",
    "Si": "#F0C8A0",
    "P": "#FF8000",
    "S": "#FFFF30",
    "Cl": "#1FF01F",
    "K": "#8F40D4",
    "Ca": "#3DFF00",
    "Cr": "#8A99C7",
    "Mn": "#9C7AC7",
    "Fe": "#E06633",
    "Co": "#F090A0",
    "Ni": "#50D050",
    "Cu": "#C88033",
    "Zn": "#7D80B0",
    "Se": "#FFA100",
    "Br": "#A62929",
    "Ag": "#C0C0C0",
    "Pd": "#006985",
    "Pt": "#D0D0E0",
    "Sn": "#668080",
    "I": "#940094",
    "Au": "#FFD123",
    "Hg": "#B8B8D0",
    "Pb": "#575961",
}


def _require_rdkit() -> None:
    if not RDKIT_AVAILABLE:
        raise RuntimeError(
            "RDKit is not installed. Install dependencies first, then retry."
        )


def _mol_from_smiles(smiles: str):
    try:
        return Chem.MolFromSmiles(smiles, sanitize=True)
    except Exception:
        return None


def _mol_from_inchi(inchi_text: str):
    try:
        return ChemInchi.MolFromInchi(inchi_text, sanitize=True, removeHs=True)
    except Exception:
        return None


def parse_molecule_input(molecule_input: str, input_format: InputFormat = "auto"):
    """Parse SMILES/InChI text into an RDKit Mol object."""
    _require_rdkit()

    text = molecule_input.strip()
    if not text:
        raise ValueError("molecule_input cannot be empty.")

    fmt = input_format.lower()
    if fmt not in {"auto", "smiles", "inchi"}:
        raise ValueError("input_format must be one of: auto, smiles, inchi.")

    if fmt == "smiles":
        mol = _mol_from_smiles(text)
        if mol is None:
            raise ValueError("Unable to parse molecule as SMILES.")
        return mol, "smiles"

    if fmt == "inchi":
        mol = _mol_from_inchi(text)
        if mol is None:
            raise ValueError("Unable to parse molecule as InChI.")
        return mol, "inchi"

    parsers = (
        (("inchi", _mol_from_inchi), ("smiles", _mol_from_smiles))
        if text.startswith("InChI=")
        else (("smiles", _mol_from_smiles), ("inchi", _mol_from_inchi))
    )
    for resolved, parser in parsers:
        mol = parser(text)
        if mol is not None:
            return mol, resolved

    raise ValueError(
        "Unable to parse molecule_input. Provide valid SMILES or InChI text."
    )


def _generate_3d_molecule(
    mol,
    optimize_geometry: bool,
    random_seed: int,
    max_optimization_iters: int,
):
    working_mol = Chem.AddHs(Chem.Mol(mol))
    params = AllChem.ETKDGv3()
    params.randomSeed = int(random_seed)
    status = AllChem.EmbedMolecule(working_mol, params)

    if status != 0:
        fallback_params = AllChem.ETKDGv3()
        fallback_params.randomSeed = int(random_seed)
        fallback_params.useRandomCoords = True
        status = AllChem.EmbedMolecule(working_mol, fallback_params)
    if status != 0:
        raise ValueError("RDKit failed to generate a 3D conformer for this molecule.")

    if optimize_geometry:
        if AllChem.MMFFHasAllMoleculeParams(working_mol):
            AllChem.MMFFOptimizeMolecule(working_mol, maxIters=max_optimization_iters)
        else:
            AllChem.UFFOptimizeMolecule(working_mol, maxIters=max_optimization_iters)

    return working_mol


def _safe_inchi(mol) -> str | None:
    try:
        return ChemInchi.MolToInchi(mol)
    except Exception:
        return None


def _build_legend_entries(mol) -> list[dict[str, str]]:
    symbols = sorted(
        {atom.GetSymbol() for atom in mol.GetAtoms()},
        key=lambda s: Chem.GetPeriodicTable().GetAtomicNumber(s),
    )
    return [{"symbol": s, "color": _ELEMENT_COLORS.get(s, "#64748b")} for s in symbols]


def _build_viewer_html(
    mol_block_3d: str,
    title: str,
    mol_download_url: str,
    sdf_download_url: str,
    render_style: RenderStyle,
    show_surface: bool,
    surface_opacity: float,
    show_atom_labels: bool,
    label_hydrogens: bool,
    label_font_size: int,
    show_legend: bool,
    enable_hover_tooltips: bool,
    allow_export_png: bool,
    legend_entries: list[dict[str, str]],
) -> str:
    serialized_mol = json.dumps(mol_block_3d)
    serialized_title = json.dumps(title)
    serialized_mol_download_url = json.dumps(mol_download_url)
    serialized_sdf_download_url = json.dumps(sdf_download_url)
    serialized_render_style = json.dumps(render_style)
    escaped_mol_download_url = html.escape(mol_download_url, quote=True)
    escaped_sdf_download_url = html.escape(sdf_download_url, quote=True)
    escaped_surface_opacity = float(surface_opacity)
    legend_html = "".join(
        [
            (
                '<div class="legend-item">'
                f'<span class="swatch" style="background: {html.escape(item["color"], quote=True)}"></span>'
                f'<span>{html.escape(item["symbol"])}</span>'
                "</div>"
            )
            for item in legend_entries
        ]
    )
    legend_display = "block" if show_legend and legend_entries else "none"
    return f"""<!doctype html>
<html lang="en">
<head>
  <meta charset="utf-8" />
  <meta name="viewport" content="width=device-width, initial-scale=1" />
  <title>RDKit 3D Viewer</title>
  <script src="{_VIEWER_JS_URL}"></script>
  <style>
    body {{
      font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif;
      margin: 0;
      background: #f8fafc;
      color: #0f172a;
    }}
    header {{
      padding: 12px 16px;
      border-bottom: 1px solid #e2e8f0;
      background: #ffffff;
      font-size: 14px;
      font-weight: 600;
    }}
    #viewer-wrap {{
      position: relative;
      width: 100%;
      height: calc(100vh - 50px);
    }}
    #viewer {{
      width: 100%;
      height: 100%;
      background: #ffffff;
    }}
    #overlay-panel {{
      position: absolute;
      top: 46px;
      left: 12px;
      z-index: 9;
      background: rgba(255, 255, 255, 0.95);
      border: 1px solid #e2e8f0;
      border-radius: 10px;
      box-shadow: 0 8px 20px rgba(15, 23, 42, 0.12);
      padding: 10px;
      min-width: 220px;
      font-size: 12px;
    }}
    #panel-toggle {{
      position: absolute;
      top: 12px;
      left: 12px;
      z-index: 10;
      border: 1px solid #cbd5e1;
      background: rgba(255, 255, 255, 0.96);
      border-radius: 8px;
      padding: 4px 8px;
      cursor: pointer;
      font-size: 12px;
      box-shadow: 0 6px 16px rgba(15, 23, 42, 0.12);
    }}
    #panel-toggle:hover {{
      background: #e2e8f0;
    }}
    .control-row {{
      display: flex;
      align-items: center;
      justify-content: space-between;
      gap: 8px;
      margin-bottom: 8px;
    }}
    .control-row label {{
      font-weight: 500;
    }}
    .control-row:last-child {{
      margin-bottom: 0;
    }}
    .control-row button {{
      border: 1px solid #cbd5e1;
      background: #f8fafc;
      border-radius: 8px;
      padding: 4px 8px;
      cursor: pointer;
      font-size: 12px;
    }}
    .control-row button:hover {{
      background: #e2e8f0;
    }}
    .control-row.measurement-row {{
      flex-wrap: wrap;
      justify-content: flex-start;
      gap: 6px;
    }}
    .mode-button {{
      min-width: 72px;
    }}
    .mode-button.active {{
      background: #dbeafe;
      border-color: #60a5fa;
      color: #1e3a8a;
      font-weight: 600;
    }}
    .control-row a {{
      border: 1px solid #cbd5e1;
      background: #f8fafc;
      border-radius: 8px;
      padding: 4px 8px;
      cursor: pointer;
      font-size: 12px;
      text-decoration: none;
      color: inherit;
      display: inline-block;
    }}
    .control-row a:hover {{
      background: #e2e8f0;
    }}
    .control-row select {{
      border: 1px solid #cbd5e1;
      border-radius: 8px;
      padding: 4px 6px;
      background: #fff;
      font-size: 12px;
    }}
    #legend {{
      display: {legend_display};
      position: absolute;
      top: 12px;
      right: 16px;
      z-index: 9;
      background: rgba(255, 255, 255, 0.92);
      border: 1px solid #e2e8f0;
      border-radius: 10px;
      box-shadow: 0 8px 20px rgba(15, 23, 42, 0.14);
      padding: 10px 12px;
      font-size: 13px;
      font-weight: 500;
      color: #0f172a;
      backdrop-filter: blur(2px);
      -webkit-backdrop-filter: blur(2px);
      max-width: min(38vw, 320px);
    }}
    #legend-items {{
      display: flex;
      align-items: center;
      gap: 8px;
      flex-wrap: wrap;
      margin-top: 6px;
    }}
    .legend-item {{
      display: flex;
      align-items: center;
      gap: 4px;
    }}
    .swatch {{
      width: 12px;
      height: 12px;
      border-radius: 999px;
      border: 1px solid #94a3b8;
      display: inline-block;
    }}
    #measurement-status {{
      margin-top: 8px;
      padding-top: 8px;
      border-top: 1px solid #e2e8f0;
      color: #334155;
      line-height: 1.35;
    }}
    #hover-status {{
      position: absolute;
      left: 12px;
      bottom: 12px;
      z-index: 9;
      background: rgba(15, 23, 42, 0.78);
      color: #f8fafc;
      border-radius: 8px;
      padding: 6px 8px;
      font-size: 12px;
      max-width: min(62vw, 420px);
      overflow: hidden;
      text-overflow: ellipsis;
      white-space: nowrap;
    }}
  </style>
</head>
<body>
  <header>
    <div id="title"></div>
  </header>
  <div id="viewer-wrap">
    <div id="viewer"></div>
    <button id="panel-toggle" type="button">Hide Panel</button>
    <div id="overlay-panel">
      <div class="control-row">
        <label for="representation-select">Representation</label>
        <select id="representation-select">
          <option value="ball_and_stick">Ball + Stick</option>
          <option value="stick">Stick</option>
          <option value="sphere">Sphere</option>
        </select>
      </div>
      <div class="control-row" id="stick-radius-row">
        <label for="stick-radius-slider">Stick Radius</label>
        <div style="display:flex;align-items:center;gap:4px;">
          <input id="stick-radius-slider" type="range" min="0.05" max="0.40" step="0.01" value="0.20" style="width:72px;" />
          <span id="stick-radius-value" style="min-width:28px;text-align:right;">0.20</span>
        </div>
      </div>
      <div class="control-row">
        <label for="surface-toggle">VDW Surface</label>
        <input id="surface-toggle" type="checkbox" />
      </div>
      <div class="control-row">
        <label for="labels-toggle">Atom Labels</label>
        <input id="labels-toggle" type="checkbox" />
      </div>
      <div class="control-row">
        <a id="download-mol" href="{escaped_mol_download_url}" download>Download MOL</a>
        <a id="download-sdf" href="{escaped_sdf_download_url}" download>Download SDF</a>
      </div>
      <div class="control-row measurement-row">
        <button id="measurement-distance" type="button" class="mode-button">Distance</button>
        <button id="measurement-angle" type="button" class="mode-button">Angle</button>
        <button id="measurement-dihedral" type="button" class="mode-button">Dihedral</button>
        <button id="measurement-clear" type="button">Clear</button>
      </div>
      <div class="control-row">
        <button id="reset-view" type="button">Reset View</button>
        <button id="download-png" type="button">Export PNG</button>
      </div>
      <div id="measurement-status">Distance mode: pick 2 atoms.</div>
    </div>
    <div id="legend">
      <span>Legend</span>
      <div id="legend-items">{legend_html}</div>
    </div>
    <div id="hover-status"></div>
  </div>
  <script>
    const molBlock = {serialized_mol};
    const title = {serialized_title};
    const molDownloadUrl = {serialized_mol_download_url};
    const sdfDownloadUrl = {serialized_sdf_download_url};
    const initialRenderStyle = {serialized_render_style};
    const initialSurfaceVisible = {str(show_surface).lower()};
    const surfaceOpacity = {escaped_surface_opacity};
    const showAtomLabels = {str(show_atom_labels).lower()};
    const labelHydrogens = {str(label_hydrogens).lower()};
    const labelFontSize = {int(label_font_size)};
    const enableHoverTooltips = {str(enable_hover_tooltips).lower()};
    const allowExportPng = {str(allow_export_png).lower()};
    document.getElementById("title").innerText = title;

    const element = document.getElementById("viewer");
    const viewer = $3Dmol.createViewer(element, {{ backgroundColor: "white" }});
    viewer.addModel(molBlock, "mol");


    const hoverStatus = document.getElementById("hover-status");
    const overlayPanel = document.getElementById("overlay-panel");
    const panelToggleButton = document.getElementById("panel-toggle");
    const representationSelect = document.getElementById("representation-select");
    const surfaceToggle = document.getElementById("surface-toggle");
    const labelsToggle = document.getElementById("labels-toggle");
    const resetButton = document.getElementById("reset-view");
    const downloadButton = document.getElementById("download-png");
    const downloadMolLink = document.getElementById("download-mol");
    const downloadSdfLink = document.getElementById("download-sdf");
    const stickRadiusSlider = document.getElementById("stick-radius-slider");
    const stickRadiusValue = document.getElementById("stick-radius-value");
    const distanceButton = document.getElementById("measurement-distance");
    const angleButton = document.getElementById("measurement-angle");
    const dihedralButton = document.getElementById("measurement-dihedral");
    const clearMeasurementButton = document.getElementById("measurement-clear");
    const measurementStatus = document.getElementById("measurement-status");

    representationSelect.value = initialRenderStyle;
    surfaceToggle.checked = initialSurfaceVisible;
    labelsToggle.checked = showAtomLabels;
    downloadButton.style.display = allowExportPng ? "inline-block" : "none";
    downloadMolLink.href = molDownloadUrl;
    downloadSdfLink.href = sdfDownloadUrl;

    const modeRequirements = {{
      distance: 2,
      angle: 3,
      dihedral: 4,
    }};
    const modeInstruction = {{
      distance: "Distance mode: pick 2 atoms.",
      angle: "Angle mode: pick 3 atoms (2nd atom is vertex).",
      dihedral: "Dihedral mode: pick 4 atoms.",
    }};
    const modeDisplayName = {{
      distance: "Distance",
      angle: "Angle",
      dihedral: "Dihedral",
    }};
    const measurementButtons = {{
      distance: distanceButton,
      angle: angleButton,
      dihedral: dihedralButton,
    }};
    const measurementState = {{
      mode: "distance",
      selectedAtoms: [],
      selectedIds: new Set(),
      selectionMarkers: [],
      shapes: [],
      labels: [],
    }};
    let panelVisible = true;

    function pointOf(atom) {{
      return {{
        x: Number(atom.x),
        y: Number(atom.y),
        z: Number(atom.z),
      }};
    }}

    function atomKey(atom) {{
      if (atom.serial !== undefined && atom.serial !== null) {{
        return `serial:${{atom.serial}}`;
      }}
      if (atom.index !== undefined && atom.index !== null) {{
        return `index:${{atom.index}}`;
      }}
      return `coord:${{Number(atom.x).toFixed(3)}}:${{Number(atom.y).toFixed(3)}}:${{Number(atom.z).toFixed(3)}}`;
    }}

    function atomDisplay(atom) {{
      const idx = atom.index ?? atom.serial;
      if (idx === undefined || idx === null) {{
        return atom.elem;
      }}
      const number = Number(idx);
      if (Number.isFinite(number)) {{
        return `${{atom.elem}}${{number + 1}}`;
      }}
      return `${{atom.elem}}${{idx}}`;
    }}

    function dot(a, b) {{
      return a.x * b.x + a.y * b.y + a.z * b.z;
    }}

    function norm(v) {{
      return Math.sqrt(dot(v, v));
    }}

    function cross(a, b) {{
      return {{
        x: a.y * b.z - a.z * b.y,
        y: a.z * b.x - a.x * b.z,
        z: a.x * b.y - a.y * b.x,
      }};
    }}

    function subtract(a, b) {{
      return {{
        x: a.x - b.x,
        y: a.y - b.y,
        z: a.z - b.z,
      }};
    }}

    function add(a, b) {{
      return {{
        x: a.x + b.x,
        y: a.y + b.y,
        z: a.z + b.z,
      }};
    }}

    function scale(v, s) {{
      return {{
        x: v.x * s,
        y: v.y * s,
        z: v.z * s,
      }};
    }}

    function clamp(value, min, max) {{
      return Math.max(min, Math.min(max, value));
    }}

    function midpoint(a, b) {{
      return {{
        x: (a.x + b.x) / 2,
        y: (a.y + b.y) / 2,
        z: (a.z + b.z) / 2,
      }};
    }}

    function setMeasurementStatus(text) {{
      measurementStatus.textContent = text;
    }}

    function setPanelVisibility(visible) {{
      panelVisible = visible;
      overlayPanel.style.display = panelVisible ? "block" : "none";
      panelToggleButton.textContent = panelVisible ? "Hide Panel" : "Show Panel";
    }}

    function clearSelectionState() {{
      measurementState.selectedAtoms = [];
      measurementState.selectedIds = new Set();
    }}

    function removeMeasurementGraphics() {{
      measurementState.selectionMarkers.forEach((shape) => viewer.removeShape(shape));
      measurementState.shapes.forEach((shape) => viewer.removeShape(shape));
      measurementState.labels.forEach((label) => viewer.removeLabel(label));
      measurementState.selectionMarkers = [];
      measurementState.shapes = [];
      measurementState.labels = [];
    }}

    function refreshModeButtons() {{
      Object.entries(measurementButtons).forEach(([mode, button]) => {{
        button.classList.toggle("active", mode === measurementState.mode);
      }});
    }}

    function startMeasurementMode(mode) {{
      measurementState.mode = mode;
      clearSelectionState();
      removeMeasurementGraphics();
      refreshModeButtons();
      setMeasurementStatus(modeInstruction[mode]);
      viewer.render();
    }}

    function clearMeasurements() {{
      clearSelectionState();
      removeMeasurementGraphics();
      setMeasurementStatus(modeInstruction[measurementState.mode]);
      viewer.render();
    }}

    function addSelectionMarker(atom) {{
      const p = pointOf(atom);
      const marker = viewer.addSphere({{
        center: p,
        radius: 0.18,
        color: "#2563eb",
        alpha: 0.65,
      }});
      measurementState.selectionMarkers.push(marker);
    }}

    function calculateDistance(a, b) {{
      const delta = subtract(a, b);
      return norm(delta);
    }}

    function calculateAngle(a, b, c) {{
      const ba = subtract(a, b);
      const bc = subtract(c, b);
      const denom = norm(ba) * norm(bc);
      if (denom === 0) {{
        return 0;
      }}
      const cosine = clamp(dot(ba, bc) / denom, -1, 1);
      return Math.acos(cosine) * 180 / Math.PI;
    }}

    function calculateDihedral(a, b, c, d) {{
      const b0 = subtract(b, a);
      const b1 = subtract(c, b);
      const b2 = subtract(d, c);
      const b1Norm = norm(b1);
      if (b1Norm === 0) {{
        return 0;
      }}
      const b1Unit = scale(b1, 1 / b1Norm);
      const v = subtract(b0, scale(b1Unit, dot(b0, b1Unit)));
      const w = subtract(b2, scale(b1Unit, dot(b2, b1Unit)));
      const x = dot(v, w);
      const y = dot(cross(b1Unit, v), w);
      return Math.atan2(y, x) * 180 / Math.PI;
    }}

    function finalizeDistanceMeasurement(atoms) {{
      const p1 = pointOf(atoms[0]);
      const p2 = pointOf(atoms[1]);
      const distance = calculateDistance(p1, p2);
      const labelText = `d = ${{distance.toFixed(2)}} Å`;

      measurementState.shapes.push(viewer.addLine({{
        start: p1,
        end: p2,
        color: "#2563eb",
        linewidth: 2,
      }}));
      measurementState.labels.push(viewer.addLabel(labelText, {{
        position: midpoint(p1, p2),
        showBackground: true,
        backgroundColor: "rgba(255,255,255,0.90)",
        fontColor: "#1e3a8a",
        fontSize: 13,
        inFront: true,
      }}));
      setMeasurementStatus(
        `${{modeDisplayName.distance}}: ${{atomDisplay(atoms[0])}} - ${{atomDisplay(atoms[1])}} | ${{labelText}}`
      );
    }}

    function finalizeAngleMeasurement(atoms) {{
      const p1 = pointOf(atoms[0]);
      const p2 = pointOf(atoms[1]);
      const p3 = pointOf(atoms[2]);
      const angle = calculateAngle(p1, p2, p3);
      const labelText = `∠ = ${{angle.toFixed(1)}}°`;

      measurementState.shapes.push(viewer.addLine({{
        start: p2,
        end: p1,
        color: "#ea580c",
        linewidth: 2,
      }}));
      measurementState.shapes.push(viewer.addLine({{
        start: p2,
        end: p3,
        color: "#ea580c",
        linewidth: 2,
      }}));
      measurementState.labels.push(viewer.addLabel(labelText, {{
        position: add(p2, {{ x: 0.25, y: 0.25, z: 0.25 }}),
        showBackground: true,
        backgroundColor: "rgba(255,255,255,0.90)",
        fontColor: "#9a3412",
        fontSize: 13,
        inFront: true,
      }}));
      setMeasurementStatus(
        `${{modeDisplayName.angle}}: ${{atomDisplay(atoms[0])}}-${{atomDisplay(atoms[1])}}-${{atomDisplay(atoms[2])}} | ${{labelText}}`
      );
    }}

    function finalizeDihedralMeasurement(atoms) {{
      const p1 = pointOf(atoms[0]);
      const p2 = pointOf(atoms[1]);
      const p3 = pointOf(atoms[2]);
      const p4 = pointOf(atoms[3]);
      const dihedral = calculateDihedral(p1, p2, p3, p4);
      const labelText = `φ = ${{dihedral.toFixed(1)}}°`;

      measurementState.shapes.push(viewer.addLine({{
        start: p1,
        end: p2,
        color: "#0f766e",
        linewidth: 2,
      }}));
      measurementState.shapes.push(viewer.addLine({{
        start: p2,
        end: p3,
        color: "#0f766e",
        linewidth: 2,
      }}));
      measurementState.shapes.push(viewer.addLine({{
        start: p3,
        end: p4,
        color: "#0f766e",
        linewidth: 2,
      }}));
      measurementState.labels.push(viewer.addLabel(labelText, {{
        position: midpoint(p2, p3),
        showBackground: true,
        backgroundColor: "rgba(255,255,255,0.90)",
        fontColor: "#134e4a",
        fontSize: 13,
        inFront: true,
      }}));
      setMeasurementStatus(
        `${{modeDisplayName.dihedral}}: ${{atomDisplay(atoms[0])}}-${{atomDisplay(atoms[1])}}-${{atomDisplay(atoms[2])}}-${{atomDisplay(atoms[3])}} | ${{labelText}}`
      );
    }}

    function finalizeMeasurement() {{
      if (measurementState.mode === "distance") {{
        finalizeDistanceMeasurement(measurementState.selectedAtoms);
      }} else if (measurementState.mode === "angle") {{
        finalizeAngleMeasurement(measurementState.selectedAtoms);
      }} else {{
        finalizeDihedralMeasurement(measurementState.selectedAtoms);
      }}
    }}

    function handleMeasurementPick(atom) {{
      if (!atom) {{
        return;
      }}
      const required = modeRequirements[measurementState.mode];
      const key = atomKey(atom);
      if (measurementState.selectedIds.has(key)) {{
        setMeasurementStatus(`Already selected ${{atomDisplay(atom)}}. Pick another atom.`);
        return;
      }}
      if (measurementState.selectedAtoms.length === 0) {{
        removeMeasurementGraphics();
      }}

      measurementState.selectedAtoms.push(atom);
      measurementState.selectedIds.add(key);
      addSelectionMarker(atom);

      const selected = measurementState.selectedAtoms.length;
      if (selected < required) {{
        const pending = required - selected;
        setMeasurementStatus(
          `${{modeDisplayName[measurementState.mode]}}: selected ${{selected}}/${{required}} atom(s), ${{pending}} more to go.`
        );
        viewer.render();
        return;
      }}

      finalizeMeasurement();
      clearSelectionState();
      viewer.render();
    }}

    let manualLabels = [];
    function clearManualLabels() {{
      manualLabels.forEach((label) => viewer.removeLabel(label));
      manualLabels = [];
    }}

    function updateAtomLabels() {{
      clearManualLabels();
      if (!labelsToggle.checked) {{
        return;
      }}
      const atoms = viewer.selectedAtoms({{}});
      atoms.forEach((atom, idx) => {{
        if (!labelHydrogens && atom.elem === "H") {{
          return;
        }}
        const atomLabel = viewer.addLabel(`${{atom.elem}}${{idx + 1}}`, {{
          position: {{ x: atom.x, y: atom.y, z: atom.z }},
          showBackground: true,
          backgroundColor: "rgba(255,255,255,0.78)",
          fontColor: "#0f172a",
          fontSize: labelFontSize,
          inFront: true
        }});
        manualLabels.push(atomLabel);
      }});
    }}

    function updateSurface() {{
      if (typeof viewer.removeAllSurfaces === "function") {{
        viewer.removeAllSurfaces();
      }}
      if (surfaceToggle.checked) {{
        viewer.addSurface($3Dmol.SurfaceType.VDW, {{
          opacity: surfaceOpacity,
          color: "white"
        }});
      }}
    }}

    function applyRepresentation() {{
      const isSphere = representationSelect.value === "sphere";
      document.getElementById("stick-radius-row").style.display = isSphere ? "none" : "flex";
      const r = parseFloat(stickRadiusSlider.value);
      const styleMap = {{
        ball_and_stick: {{ stick: {{ radius: r }}, sphere: {{ scale: 0.3 }} }},
        stick: {{ stick: {{ radius: r }} }},
        sphere: {{ sphere: {{ scale: 0.48 }} }},
      }};
      const style = styleMap[representationSelect.value] || styleMap.ball_and_stick;
      viewer.setStyle({{}}, style);
      updateSurface();
      updateAtomLabels();
      viewer.render();
    }}

    if (enableHoverTooltips) {{
      viewer.setHoverable({{}}, true,
        function(atom) {{
          if (!atom) {{
            return;
          }}
          const x = Number(atom.x).toFixed(2);
          const y = Number(atom.y).toFixed(2);
          const z = Number(atom.z).toFixed(2);
          hoverStatus.textContent = `Atom ${{atom.elem}}  x:${{x}} y:${{y}} z:${{z}}`;
        }},
        function() {{
          hoverStatus.textContent = "Hover (and click) an atom to inspect element and coordinates";
        }}
      );
    }} else {{
      hoverStatus.style.display = "none";
    }}
    viewer.setClickable({{}}, true, function(atom) {{
      handleMeasurementPick(atom);
    }});

    representationSelect.addEventListener("change", applyRepresentation);
    surfaceToggle.addEventListener("change", applyRepresentation);
    labelsToggle.addEventListener("change", applyRepresentation);
    stickRadiusSlider.addEventListener("input", () => {{
      stickRadiusValue.textContent = parseFloat(stickRadiusSlider.value).toFixed(2);
      applyRepresentation();
    }});
    resetButton.addEventListener("click", () => {{
      viewer.zoomTo();
      viewer.render();
    }});
    downloadButton.addEventListener("click", () => {{
      if (!allowExportPng) {{
        return;
      }}
      const dataUri = viewer.pngURI();
      const link = document.createElement("a");
      link.href = dataUri;
      link.download = `molecule-${{Date.now()}}.png`;
      document.body.appendChild(link);
      link.click();
      link.remove();
    }});
    distanceButton.addEventListener("click", () => startMeasurementMode("distance"));
    angleButton.addEventListener("click", () => startMeasurementMode("angle"));
    dihedralButton.addEventListener("click", () => startMeasurementMode("dihedral"));
    clearMeasurementButton.addEventListener("click", clearMeasurements);
    panelToggleButton.addEventListener("click", () => {{
      setPanelVisibility(!panelVisible);
    }});

    hoverStatus.textContent = "Hover (and click) an atom to inspect element and coordinates";
    setPanelVisibility(true);
    refreshModeButtons();
    setMeasurementStatus(modeInstruction[measurementState.mode]);
    applyRepresentation();
    viewer.zoomTo();
    viewer.render();
  </script>
</body>
</html>
"""


def _persist_viewer_html(
    mol_block_3d: str,
    viewer_dir: Path,
    viewer_base_url: str,
    title: str,
    viewer_max_files: int | None,
    viewer_ttl_seconds: int | None,
    render_style: RenderStyle,
    show_surface: bool,
    surface_opacity: float,
    show_atom_labels: bool,
    label_hydrogens: bool,
    label_font_size: int,
    show_legend: bool,
    enable_hover_tooltips: bool,
    allow_export_png: bool,
    legend_entries: list[dict[str, str]],
) -> tuple[str, Path, str, Path, str, Path, str]:
    def to_sdf_text(mol_block: str) -> str:
        return f"{mol_block.rstrip()}\n$$$$\n"

    viewer_dir.mkdir(parents=True, exist_ok=True)
    viewer_id = uuid.uuid4().hex
    tmp_file = viewer_dir / f".{viewer_id}.html.tmp"
    tmp_mol_file = viewer_dir / f".{viewer_id}.mol.tmp"
    tmp_sdf_file = viewer_dir / f".{viewer_id}.sdf.tmp"
    viewer_file = viewer_dir / f"{viewer_id}.html"
    mol_file = viewer_dir / f"{viewer_id}.mol"
    sdf_file = viewer_dir / f"{viewer_id}.sdf"
    viewer_url = f"{viewer_base_url.rstrip('/')}/{viewer_id}.html"
    mol_download_url = f"{viewer_base_url.rstrip('/')}/{viewer_id}.mol"
    sdf_download_url = f"{viewer_base_url.rstrip('/')}/{viewer_id}.sdf"

    tmp_mol_file.write_text(mol_block_3d, encoding="utf-8")
    tmp_mol_file.replace(mol_file)
    tmp_sdf_file.write_text(to_sdf_text(mol_block_3d), encoding="utf-8")
    tmp_sdf_file.replace(sdf_file)
    tmp_file.write_text(
        _build_viewer_html(
            mol_block_3d=mol_block_3d,
            title=title,
            mol_download_url=mol_download_url,
            sdf_download_url=sdf_download_url,
            render_style=render_style,
            show_surface=show_surface,
            surface_opacity=surface_opacity,
            show_atom_labels=show_atom_labels,
            label_hydrogens=label_hydrogens,
            label_font_size=label_font_size,
            show_legend=show_legend,
            enable_hover_tooltips=enable_hover_tooltips,
            allow_export_png=allow_export_png,
            legend_entries=legend_entries,
        ),
        encoding="utf-8",
    )
    tmp_file.replace(viewer_file)
    _cleanup_viewer_files(
        viewer_dir=viewer_dir,
        viewer_max_files=viewer_max_files,
        viewer_ttl_seconds=viewer_ttl_seconds,
        protected={viewer_file.name, mol_file.name, sdf_file.name},
    )
    return (
        viewer_id,
        viewer_file,
        viewer_url,
        mol_file,
        mol_download_url,
        sdf_file,
        sdf_download_url,
    )


def _remove_viewer_bundle(
    viewer_dir: Path, stem: str, protected: set[str] | None = None
) -> int:
    protected = protected or set()
    removed_count = 0
    for suffix in (".html", ".mol", ".sdf"):
        file_path = viewer_dir / f"{stem}{suffix}"
        if file_path.name in protected:
            continue
        if file_path.exists():
            file_path.unlink(missing_ok=True)
            removed_count += 1
    return removed_count


@contextlib.contextmanager
def _cleanup_lock(viewer_dir: Path):
    lock_file_path = viewer_dir / ".cleanup.lock"
    lock_file_path.parent.mkdir(parents=True, exist_ok=True)
    with lock_file_path.open("a+", encoding="utf-8") as lock_file:
        if fcntl is not None:
            fcntl.flock(lock_file.fileno(), fcntl.LOCK_EX)
        try:
            yield
        finally:
            if fcntl is not None:
                fcntl.flock(lock_file.fileno(), fcntl.LOCK_UN)


def _sorted_html_files(viewer_dir: Path) -> list[Path]:
    files_with_mtime: list[tuple[float, Path]] = []
    for file_path in viewer_dir.glob("*.html"):
        try:
            files_with_mtime.append((file_path.stat().st_mtime, file_path))
        except FileNotFoundError:
            continue
    files_with_mtime.sort(key=lambda item: item[0])
    return [file_path for _, file_path in files_with_mtime]


def _cleanup_viewer_files(
    viewer_dir: Path,
    viewer_max_files: int | None,
    viewer_ttl_seconds: int | None,
    protected: set[str] | None = None,
) -> None:
    protected = protected or set()
    removed_count = 0

    with _cleanup_lock(viewer_dir):
        html_files = _sorted_html_files(viewer_dir)
        now = time.time()

        if viewer_ttl_seconds is not None:
            for file_path in list(html_files):
                if file_path.name in protected:
                    continue
                try:
                    file_age = now - file_path.stat().st_mtime
                except FileNotFoundError:
                    html_files.remove(file_path)
                    continue
                if file_age > viewer_ttl_seconds:
                    removed_count += _remove_viewer_bundle(
                        viewer_dir=viewer_dir, stem=file_path.stem, protected=protected
                    )
                    html_files.remove(file_path)

        if viewer_max_files is not None and len(html_files) > viewer_max_files:
            for file_path in list(html_files):
                if len(html_files) <= viewer_max_files:
                    break
                if file_path.name in protected:
                    continue
                removed_count += _remove_viewer_bundle(
                    viewer_dir=viewer_dir, stem=file_path.stem, protected=protected
                )
                html_files.remove(file_path)

        for orphan in list(viewer_dir.glob("*.mol")) + list(viewer_dir.glob("*.sdf")):
            if orphan.name in protected:
                continue
            html_pair = viewer_dir / f"{orphan.stem}.html"
            if not html_pair.exists():
                orphan.unlink(missing_ok=True)
                removed_count += 1

    if removed_count:
        logger.info("cleaned %s old viewer files from %s", removed_count, viewer_dir)


def build_3d_payload(
    molecule_input: str,
    input_format: InputFormat = "auto",
    include_hydrogens: bool = False,
    optimize_geometry: bool = True,
    random_seed: int = 61453,
    max_optimization_iters: int = 1000,
    viewer_dir: Path | str = Path("viewer_artifacts"),
    viewer_base_url: str = "http://127.0.0.1:8000/viewer",
    viewer_max_files: int | None = 500,
    viewer_ttl_seconds: int | None = 86400,
    render_style: RenderStyle = "ball_and_stick",
    show_surface: bool = False,
    surface_opacity: float = 0.35,
    show_atom_labels: bool = False,
    label_hydrogens: bool = False,
    label_font_size: int = 12,
    show_legend: bool = True,
    enable_hover_tooltips: bool = True,
    allow_export_png: bool = True,
) -> dict[str, object]:
    """Build 3D mol block and persist a local viewer HTML."""
    _require_rdkit()
    if render_style not in {"ball_and_stick", "stick", "sphere"}:
        raise ValueError(
            "render_style must be one of: ball_and_stick, stick, sphere."
        )
    if not 0 <= surface_opacity <= 1:
        raise ValueError("surface_opacity must be within [0, 1].")
    if label_font_size <= 0:
        raise ValueError("label_font_size must be > 0.")

    parsed_mol, resolved_format = parse_molecule_input(
        molecule_input=molecule_input, input_format=input_format
    )
    mol_3d = _generate_3d_molecule(
        mol=parsed_mol,
        optimize_geometry=optimize_geometry,
        random_seed=random_seed,
        max_optimization_iters=max_optimization_iters,
    )

    output_mol = Chem.Mol(mol_3d) if include_hydrogens else Chem.RemoveHs(mol_3d)
    neutral_mol = Chem.RemoveHs(Chem.Mol(mol_3d))
    mol_block_3d = Chem.MolToMolBlock(output_mol)
    legend_entries = _build_legend_entries(output_mol)

    title = f"3D molecule ({resolved_format})"
    (
        viewer_id,
        viewer_file,
        viewer_url,
        mol_file,
        mol_download_url,
        sdf_file,
        sdf_download_url,
    ) = _persist_viewer_html(
        mol_block_3d=mol_block_3d,
        viewer_dir=Path(viewer_dir),
        viewer_base_url=viewer_base_url,
        title=title,
        viewer_max_files=viewer_max_files,
        viewer_ttl_seconds=viewer_ttl_seconds,
        render_style=render_style,
        show_surface=show_surface,
        surface_opacity=surface_opacity,
        show_atom_labels=show_atom_labels,
        label_hydrogens=label_hydrogens,
        label_font_size=label_font_size,
        show_legend=show_legend,
        enable_hover_tooltips=enable_hover_tooltips,
        allow_export_png=allow_export_png,
        legend_entries=legend_entries,
    )

    return {
        "input": molecule_input,
        "input_format_requested": input_format,
        "input_format_resolved": resolved_format,
        "canonical_smiles": Chem.MolToSmiles(neutral_mol, canonical=True),
        "inchi": _safe_inchi(neutral_mol),
        "formula": rdMolDescriptors.CalcMolFormula(neutral_mol),
        "exact_mass": round(Descriptors.ExactMolWt(neutral_mol), 6),
        "num_atoms": output_mol.GetNumAtoms(),
        "num_bonds": output_mol.GetNumBonds(),
        "mol_block_3d": mol_block_3d,
        "viewer_id": viewer_id,
        "viewer_url": viewer_url,
        "viewer_file_path": str(viewer_file.resolve()),
        "mol_file_path": str(mol_file.resolve()),
        "sdf_file_path": str(sdf_file.resolve()),
        "mol_download_url": mol_download_url,
        "sdf_download_url": sdf_download_url,
        "viewer_options": {
            "render_style": render_style,
            "show_surface": show_surface,
            "surface_opacity": surface_opacity,
            "show_atom_labels": show_atom_labels,
            "label_hydrogens": label_hydrogens,
            "label_font_size": label_font_size,
            "show_legend": show_legend,
            "enable_hover_tooltips": enable_hover_tooltips,
            "allow_export_png": allow_export_png,
        },
    }
