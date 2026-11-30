# PharmState Atlas 本地分析工具数据

版本 `pharmstate-tools-20261130` 配合本地预览目录 `r1-table1-20261124-s6`。运行时只读。构建器核对已有药敏来源、历史分析交付文件的 SHA-256、同株同药主签名的 72 个冻结配对、19 株 Utrecht 培养物的 60 条原始终点记录及本次通路分析的分母。

## 查询

| 路径 | 内容 |
|---|---|
| `GET /api/tools/pathways` | 历史 50 个 Hallmark、164 个模型与排名背景组合、8,199 个可用富集值。本次固定的 DNA 修复读数按供者、模型与基因集合展示，含共同支持、留一范围、配对对照及下载字段。 |
| `GET /api/tools/paired-response` | 每次选择固定研究、药物、来源签名、评分方法与实测终点。返回可逐株核对的点和供者统计。 |
| `GET /api/tools/sources/{key}` | 仅下载版本清单登记的来源文件。服务端先校验 SHA-256。CSV 行号计入第 1 行表头。 |

两项 JSON 使用版本内容指纹和 HTTP 条件缓存。所有输入来源的路径与 SHA-256 均列在 [manifest.json](snapshot/manifest.json)。网站在启动后的首次请求加载冻结快照，更新完数据后重启本地预览即可生效。

## 口径

历史 `qWithin` 沿用 fgsea 单次比较的校正值，`qFamily` 沿用同一模型族、同一排名背景下合并的校正。归档表中未列出的通路保留缺失。新案例的效应量是供者培养株内的表达均值差。两种单位分别展示。

Krieger 的预设主签名与同药替代签名保留原始来源。常规 AUC 和全部测得的 LD50 展示供者 Spearman ρ、10,000 次供者重抽样的双侧 95% 百分位描述区间（种子 20261130）。只要所选 LD50 序列含右删失，就保留下界并留空普通秩相关。Utrecht 按株核对 S2b 原行并取重复测量中位数。图点每株一个，同一供者的两株在相关汇总时对两轴各取均值，再对 18 人等权。新的 DNA 修复配对图复用该预设案例的 20,000 次重抽样结果。上述交互式单药相关有各自的样本量和终点；六药汇总与独立供者留出预测沿用原分析。

## 复跑

在分析型文章课题目录（含 `PharmState Atlas` 和 `PharmState-Research`）打开 PowerShell。构建需要 NumPy。配置本地服务时保留 `analysis-data/snapshot` 与来源目录的相对关系。

```powershell
python -B -X utf8 './PharmState Atlas/analysis-data/build.py'
python -B -X utf8 './PharmState-Research/exploration/pharmstate_tools_20261130/webdata/verify_snapshot.py'
& './PharmState Atlas/Start-Preview.ps1' -Restart
python -B -X utf8 './PharmState-Research/exploration/pharmstate_tools_20261130/webdata/verify_snapshot.py' --http
```

构建在全部来源核对后写入按内容指纹命名的文件，最后原子切换清单。复核脚本逐行比对来源，用独立的平均秩算法再次计算可估的供者相关系数。运行结果分别保存为 `file_checks.json` 与 `http_checks.json`。
