---
name: rcy3-network-drafts
description: 用 R 的 RCy3 和 Cytoscape 把已经冻结的 rnp 网络表绘制成可手调的成分–靶点–疾病网络和 STRING PPI 初稿；读取 manifest 里的 Type 样式映射与 CyREST 地址，不负责交集、网络构造或 STRING 下载。
---

# RCy3 网络图初稿

本 skill 是 `rnp network` 之后的**表达层**，不是网络分析本身，也不重写拓扑/hub/MCODE 算法。它只接受已经冻结、已审计的节点/边表，输出每张图可继续手调的 `.cys`、PNG、SVG 和审计表。适配器生成的 `manifest.tsv` 及规范化表是唯一事实来源（确定性、同输入字节一致）；经 Cytoscape/RCy3 渲染产出的 `.cys`、PNG、SVG **不可字节复现**（`session_audit.tsv` 的 SHA-256 仅记录当次产物完整性）。缺 Cytoscape/CyREST 时 `preflight.R` 与 `render_drafts.R` 均会在创建输出目录前干净拒绝并明确报错（退出码 2）。

1. **核对输入。** 确定疾病、组别和当前验证版网络；节点/边必须来自 `rnp network` 或用户提供的、同物种同交集的审计 PPI。需要构造交集网络时，先用 `network-pharmacology-build-network` 或项目的 `rnp` 流程；不要在画图阶段改网络。
2. **准备 manifest。** 在仓库根目录运行 adapter，把一个或多个 `rnp network` 组目录转成规范化表和 manifest：

   ```powershell
   uv run python scripts/prepare_rcy3_manifest.py `
     --network-dir results/<run_id>/network `
     --reference-cys <用户提供的参考.cys> `
     --out results/<run_id>/figures
   ```

   CTD 组必须恰好有一个 `Disease` 节点；化合物缩写来自 `node_attributes.tsv` 的 `MOLID`。PPI 是可选输入，须另行提供已审计的 `--ppi-nodes` / `--ppi-edges`，并保留原始 STRING 参数和未解析基因。
3. **检查 manifest。** 每行包含 `key,kind,nodes,edges,reference_cys,reference_view,type_map,cyrest_host,cyrest_port`。`type_map` 是显式的 `Type=shape,fill,width,height,font` 映射（`;` 分隔），renderer 不再从参考会话的旧形状反推 Type；`cyrest_host/port` 也由 manifest 提供。需要改样式或端口时，在生成 manifest 时用 `--type-map`、`--cyrest-host`、`--cyrest-port` 覆盖，不要改脚本常量。
4. **预检并渲染。** 先用一个**专用空白 Cytoscape 会话**（不要直接关闭别人正在用的会话）；保存好现有工作后切换到空白会话，或换一台测试机。运行：

   ```powershell
   Rscript skills/rcy3-network-drafts/scripts/preflight.R 1234
   ```

   只有看到 `PREFLIGHT_OK` 才继续。指定一个新的输出目录：

   ```powershell
   Rscript skills/rcy3-network-drafts/scripts/render_drafts.R `
     results/<run_id>/figures/manifest.tsv `
     results/<run_id>/figures/v1
   ```

   成分图采用外围成分、中央靶点、右侧疾病节点，按 manifest 的 Type 映射着色和定尺寸；PPI 按当前显示的无向边计算 Degree 并布置同心环。如果参考模板缺少所需 visual property，脚本会失败，不会静默套用旧形状。
5. **验收并交付。** 先跑自动后检：

   ```powershell
   uv run python scripts/check_rcy3_acceptance.py results/<run_id>/figures/v1
   ```

   通过后再人工打开 `.cys` 抽看形状/标签/布局，确认节点/边数、样式、坐标和 PNG/SVG 非空；完整清单和记录表见 `docs/network-figures-acceptance.md`。交付每张图的 `.cys`、PNG、SVG，并附输入哈希和软件版本。让用户在 Cytoscape 中打开 `.cys` 后另存手调版，不把参考 `.cys` 或本地路径提交进仓库。

科学措辞：CTD 图是预测的成分–靶点–疾病关联；PPI 图是 STRING `functional` 关联，不是物理相互作用。Degree 只描述当前显示的边。图中省略的节点、未映射基因和孤立节点必须保留在原始记录中；画图不是新的实验证据。
