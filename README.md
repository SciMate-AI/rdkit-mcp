# RDKit MCP 3D Server

基于 `Python + FastMCP + RDKit` 的分子结构服务。
输入 `SMILES` 或 `InChI`，返回：
- 3D `MolBlock` 数据
- 本地可打开的 3D 可视化页面链接（`viewer_url`）
- 可直接下载的 `MolBlock(.mol)` 与 `SDF(.sdf)` 链接
- 分子基础信息（分子式、精确质量、canonical SMILES 等）
- 交互式可视化控件（表示切换、VDW 表面、标签开关、MOL/SDF 下载、PNG 导出、悬停原子信息、Distance/Angle/Dihedral 测量）

## 1. 环境要求

- Python `3.10` - `3.13`
- Linux / macOS（Windows 建议 WSL 或 conda）
- 能安装 RDKit（推荐 conda-forge）

## 2. 安装（项目目录内）

当前项目使用独立虚拟环境 `.venv`。

```bash
cd /home/milsonson/rdkit-mcp
python3 -m venv .venv
source .venv/bin/activate
pip install -U pip
pip install -r requirements.txt
pip install -e .
```

如需开发测试：

```bash
pip install -e ".[dev]"
```

## 3. 启动服务

### 3.1 SSE 模式（默认）

```bash
source .venv/bin/activate
RDKIT_MCP_TRANSPORT=sse \
python server.py
```

默认地址：
- 健康检查：`http://127.0.0.1:8000/health`
- MCP SSE：`http://127.0.0.1:8000/sse`
- Viewer：`http://127.0.0.1:8000/viewer/<viewer_id>.html`

### 3.2 Streamable HTTP 模式（给 `codex mcp add --url` 用）

`codex mcp add --url` 只支持 streamable HTTP，不是 SSE。

```bash
source .venv/bin/activate
RDKIT_MCP_TRANSPORT=streamable-http \
RDKIT_MCP_PORT=8011 \
python server.py
```

此时 MCP URL 通常为：`http://127.0.0.1:8011/mcp`

## 4. 在 Codex 里接入

1) 先启动上面的 streamable HTTP 服务（保持该终端运行）

2) 在另一个终端执行：

```bash
codex mcp add rdkit3d --url http://127.0.0.1:8011/mcp
codex mcp list
```

3) 在 Codex 对话中调用工具 `rdkit3d.build_3d_structure`

## 5. 工具接口

工具名：`build_3d_structure`

主要参数：
- `molecule_input`：SMILES 或 InChI 文本
- `input_format`：`auto | smiles | inchi`
- `include_hydrogens`：输出中是否保留氢
- `optimize_geometry`：是否进行力场优化
- `max_optimization_iters`：几何优化迭代上限（默认 1000）
- `render_style`：初始渲染风格（`ball_and_stick | stick | sphere`）
- `show_surface`：是否默认显示 VDW 表面
- `surface_opacity`：表面透明度（`0.0-1.0`）
- `show_atom_labels`：是否显示原子标签（如 `C1`、`O2`）
- `label_hydrogens`：标签是否包含氢
- `label_font_size`：标签字体大小
- `show_legend`：是否显示元素图例
- `enable_hover_tooltips`：是否启用原子悬停信息
- `allow_export_png`：是否显示 PNG 导出按钮

返回字段（节选）：
- `mol_block_3d`
- `viewer_url`
- `viewer_file_path`
- `mol_download_url`
- `sdf_download_url`
- `mol_file_path`
- `sdf_file_path`
- `canonical_smiles`
- `inchi`
- `formula`
- `exact_mass`
- `num_atoms`
- `num_bonds`
- `viewer_options`

## 6. 常用环境变量

- `RDKIT_MCP_HOST`（默认 `127.0.0.1`）
- `RDKIT_MCP_PORT`（默认 `8000`）
- `RDKIT_MCP_SSE_PATH`（默认 `/sse`）
- `RDKIT_MCP_TRANSPORT`（默认 `sse`，可选 `sse | streamable-http | stdio`）
- `RDKIT_MCP_PUBLIC_HOST`（用于返回给客户端的可访问主机名）
- `RDKIT_MCP_VIEWER_BASE_URL`（覆盖默认 viewer URL 前缀）
- `RDKIT_MCP_VIEWER_DIR`（默认 `viewer_artifacts`）
- `RDKIT_MCP_VIEWER_MAX_FILES`（默认 `500`，设 `0/off/none` 表示不限制）
- `RDKIT_MCP_VIEWER_TTL_SECONDS`（默认 `86400`，设 `0/off/none` 表示不按时间清理）

说明：当绑定地址是 `0.0.0.0` 或 `::` 时，返回 URL 的默认主机会自动回退为 `127.0.0.1`。

## 7. 测试

```bash
source .venv/bin/activate
PYTHONPATH=src pytest -q
```

代码检查（可选）：

```bash
source .venv/bin/activate
ruff check .
```

## 8. 常见问题

1. `codex mcp add --url` 连接失败
- 原因：服务跑在 SSE 模式。
- 处理：用上面的 streamable HTTP 启动命令。

2. 看不到图例或标签
- 确认工具参数：`show_legend=true`、`show_atom_labels=true`。
- 重新生成新的 `viewer_url`，避免打开旧的缓存页面。
- 图例颜色已覆盖常见药化元素（如 `Si/Se/B/Na/K/Mg/Fe/Zn/Pd/Pt`）。

3. 页面加载后想切换显示风格
- 页面左上角有控制面板，可直接切换 `Ball+Stick/Stick/Sphere`，并可开启 VDW 表面。
- `Download MOL / Download SDF` 可直接下载结构文件。
- `Export PNG` 可导出当前视角截图。
- `Distance / Angle / Dihedral` 支持点选原子测量，`Clear` 清空当前测量结果。

4. RDKit 安装报错
- 优先使用 conda-forge 安装 RDKit，再执行 `pip install -e .`。

## 9. 官方参考

- FastMCP docs: https://gofastmcp.com/
- MCP Python SDK: https://github.com/modelcontextprotocol/python-sdk
- RDKit install: https://www.rdkit.org/new_docs/Install.html
- RDKit InChI API: https://www.rdkit.org/docs/source/rdkit.Chem.inchi.html
- RDKit 3D embedding API: https://www.rdkit.org/docs/source/rdkit.Chem.rdDistGeom.html

## 10. Docker 与 Google Cloud Run 部署

### 10.1 本地构建并运行 Docker

```bash
cd /home/milsonson/rdkit-mcp
docker build -t rdkit-mcp:latest .
docker run --rm -p 8080:8080 \
  -e RDKIT_MCP_VIEWER_BASE_URL=http://127.0.0.1:8080/viewer \
  rdkit-mcp:latest
```

容器默认：
- `RDKIT_MCP_TRANSPORT=streamable-http`
- `RDKIT_MCP_HOST=0.0.0.0`
- `RDKIT_MCP_PORT=8080`（如存在 `PORT` 会自动跟随）

本地访问：
- `http://127.0.0.1:8080/health`
- `http://127.0.0.1:8080/mcp`

### 10.2 部署到 Google Cloud Run（Artifact Registry）

1. 设置变量

```bash
PROJECT_ID="<your-gcp-project-id>"
REGION="us-central1"
REPO="rdkit-mcp"
IMAGE="rdkit-mcp"
SERVICE="rdkit-mcp"
```

2. 开启 API 并创建镜像仓库

```bash
gcloud config set project "${PROJECT_ID}"
gcloud services enable run.googleapis.com artifactregistry.googleapis.com cloudbuild.googleapis.com
gcloud artifacts repositories create "${REPO}" \
  --repository-format=docker \
  --location="${REGION}" \
  --description="RDKit MCP images"
gcloud auth configure-docker "${REGION}-docker.pkg.dev"
```

3. 构建并推送镜像

```bash
IMAGE_URI="${REGION}-docker.pkg.dev/${PROJECT_ID}/${REPO}/${IMAGE}:latest"
docker build --platform linux/amd64 -t "${IMAGE_URI}" .
docker push "${IMAGE_URI}"
```

4. 首次部署 Cloud Run

```bash
gcloud run deploy "${SERVICE}" \
  --image "${IMAGE_URI}" \
  --region "${REGION}" \
  --allow-unauthenticated
```

5. 回填 `viewer` 对外 URL（非常关键）

```bash
SERVICE_URL="$(gcloud run services describe "${SERVICE}" --region "${REGION}" --format='value(status.url)')"
gcloud run services update "${SERVICE}" \
  --region "${REGION}" \
  --set-env-vars "RDKIT_MCP_VIEWER_BASE_URL=${SERVICE_URL}/viewer,RDKIT_MCP_TRANSPORT=streamable-http"
```

部署完成后：
- MCP URL：`${SERVICE_URL}/mcp`
- 健康检查：`${SERVICE_URL}/health`
