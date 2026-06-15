# TE Annotation Statistics

Transposable Element (TE) 注释统计工具，用于汇总 RepeatMasker 和 WUBlastX 的注释结果。

## 功能

- 解析 RepeatMasker 输出（`*.fasta.out`）和 WUBlastX 合并注释（`*.merged.annot`）
- 按 TE 大类（DNA、LINE、SINE、LTR 等）统计覆盖长度和数量
- LTR 子类细分：Gypsy、Copia、Other
- Combined TEs 合并去重（同类型、同染色体、相同起始/终止位置）
- 输出格式：TXT、TSV、HTML（美观可视化报告）
- 详细子类统计

## 用法

```bash
python3 analyze_te.py <TE_proteins> <De_novo_RepBase> <genome_length> [-o output_prefix]
```

### 参数说明

| 参数 | 说明 |
|------|------|
| `te_proteins` | TE proteins 文件（WUBlastX 结果，如 `drsa.merged.annot`） |
| `de_novo_repbase` | De novo + RepBase 文件（RepeatMasker 结果，如 `drsa.fasta.out`） |
| `genome_length` | 基因组长度（bp） |
| `-o` | 输出文件前缀（可选，默认当前目录下 `TE_summary_table`） |

### 示例

```bash
# 基本用法
python3 analyze_te.py drsa.merged.annot drsa.fasta.out 714274952

# 指定输出路径
python3 analyze_te.py drsa.merged.annot drsa.fasta.out 714274952 -o /path/to/output
```

## 输入文件格式

### drsa.fasta.out（RepeatMasker 输出）

- 第 5 列：染色体名
- 第 6-7 列：起始/终止位置
- 第 11 列：TE 分类（如 `LTR/Gypsy`、`DNA/hAT`）

### drsa.merged.annot（WUBlastX 合并注释）

- 第 4 列：染色体名
- 第 5-6 列：起始/终止位置
- 第 9 列：TE 类型（如 `LTR/Gypsy`、`LTR/Copia`）

## 输出文件

| 文件 | 说明 |
|------|------|
| `TE_summary_table.txt` | 摘要表（文本格式） |
| `TE_summary_table.tsv` | 摘要表（TSV 格式，Excel 可打开） |
| `TE_summary_table_detail.txt` | 详细子类统计（文本格式） |
| `TE_summary_table_detail.tsv` | 详细子类统计（TSV 格式） |
| `TE_summary_table.html` | 美观 HTML 报告（含概览卡片、表格） |

## 输出示例

### 摘要表

```
Type           TE proteins                             De novo + repbase                       Combined TEs                                        
                     Count       Length (Bp)       %       Count       Length (Bp)       %     Count (raw)   Count (dedup)       Length (Bp)       %
---------------------------------------------------------------------------------------------------------------------------------------------------
DNA                     0                 0    0.00     494,292       123,943,732   17.35         494,292         494,286       123,943,732   17.35
LINE                    0                 0    0.00      74,394        20,432,328    2.86          74,394          74,394        20,432,328    2.86
SINE                    0                 0    0.00      23,273         4,398,029    0.62          23,273          23,273         4,398,029    0.62
LTR               121,144        62,921,565    8.81     522,742       276,546,420   38.72         643,886         643,861       278,659,628   39.01
  LTR-Gypsy          56,482        30,741,733    4.30     235,965       139,281,945   19.50         292,447         292,435       141,118,814   19.76
  LTR-Copia          64,662        32,179,832    4.51     256,342       118,109,470   16.54         321,004         320,991       118,385,809   16.57
Other                   0                 0    0.00       5,697         4,381,368    0.61           5,697           5,697         4,381,368    0.61
---------------------------------------------------------------------------------------------------------------------------------------------------
Total               121,144        62,916,561    8.81   1,120,398       409,500,219   57.33       1,241,542       1,241,511       409,876,129   57.38
```

## 统计逻辑

- **TE proteins**：WUBlastX 蛋白比对结果
- **De novo + RepBase**：RepeatMasker 从头预测 + RepBase 库比对结果
- **Combined TEs**：合并两个数据集
  - `Count (raw)`：简单相加
  - `Count (dedup)`：同类型、同染色体、相同起始/终止位置去重
- **覆盖长度**：同类型内合并重叠区间后统计

## License

MIT