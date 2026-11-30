# PharmState Atlas 高级检索数据

此快照对应 2026-11-24 的 R1–R4 整合工作稿 S6 版。四个原文件的字节副本在 `sources/` 中。[来源清单](manifest.json)记录工作稿位置、作者出处、原始路径、冻结日期、文件指纹和适用范围。

| 来源键 | 行或对象的单位 | 用途 |
|---|---|---|
| `krieger-scores` | 132 条，12 株 PDO × 11 个来源特异签名 | 每条包含 UCell 和 Beyondcell 的 PDO 中位分数及可评细胞数。六种实测药物各有一个预定主签名，另外保留五个来源签名。 |
| `krieger-response` | 72 条，12 株 PDO × 6 种实测药物 | 作者补表 6 的 72 小时增殖抑制 AUC、细胞死亡 AUC 和 LD50（nM）。39 个 LD50 是右删失的下界。 |
| `utrecht-response` | 60 条，19 株 PDO、18 位供者 | GSE64392 研究的作者 S2b 表中伊立替康母药（药号 1088）的 6 天相对活力 AUC，每株贡献 2–6 条记录。 |
| `signature-definitions` | 11 个定义 | 按来源和签名 ID 定位上下调臂、原药物名称、库内原 ID 与 CID。每臂 250 个原始基因符号，共 4,398 个不同符号。 |

Krieger 两个 AUC 的数值越大分别表示抑制越强、死亡效应越强，负读数按原记录保留。LD50 的原字符串、删失指示和数值字段分别保存。乌得勒支 AUC 越大表示剩余活力越高。签名所属基因用于查询基因表成员关系。文章 R2 的回顾性六药对照未达到预设的预测标准。乌得勒支的统计解释限于该队列体外培养株，传代及分装对应关系未核实。

## 存储与复核

`evidence_source` 保存三份 CSV 及一份 JSON 的指纹、行数和出处。`evidence_record` 按版本、来源、CSV 行号保存共 264 条原始字段字典，第一行为表头。`evidence_signature` 按版本和签名 ID 保存原始 JSON 对象。签名成员关系和检测次数各有独立计数。跨研究查询需同时携带研究键，Krieger 的配对键为研究内 PDO 与药物，乌得勒支记录保留原作者 S2b 行号。

使用以下命令导入到本机 3317 端口的独立 `lumen_atlas` 库并复核。导入器核验数据目录、账号及目录版本的 `local_preview` 状态，持有互斥锁，在一个事务内写入并逐项读回。已有版本再次导入时执行等值核查。

```powershell
& 'C:\Python314\python.exe' -B -X utf8 'F:\课题\类器官数据\01_分析型文章与PharmState Atlas\PharmState Atlas\evidence\import_evidence.py' --verify-originals
& 'C:\Python314\python.exe' -B -X utf8 'F:\课题\类器官数据\01_分析型文章与PharmState Atlas\PharmState Atlas\evidence\import_evidence.py' --check-only
```

`--verify-originals` 还会与原项目的四个文件按字节比对，并按 PDO × 药物与已核验的 72 配对表逐字段比对实测项。`--check-only` 使用只读账号，包括三个证据表的逐行核查。
