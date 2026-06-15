#!/usr/bin/env python3
"""
TE注释统计 - 标准格式输出
TE proteins = WUBlastX结果 (第9列Type)
De novo + repbase = RepeatMasker结果 (第11列class/family)
Combined = 合并（同类型同染色体同位置去重）

用法:
  python3 analyze_te.py <TE_proteins> <De_novo_RepBase> <genome_length> [-o output_prefix]

示例:
  python3 analyze_te.py drsa.merged.annot drsa.fasta.out 714274952
  python3 analyze_te.py drsa.merged.annot drsa.fasta.out 714274952 -o /path/to/output
"""
import argparse
import os
from collections import defaultdict

# ─────────────────────────────────────────────
# 区间合并
# ─────────────────────────────────────────────
def merge_intervals(intervals):
    if not intervals:
        return []
    sorted_intervals = sorted(intervals, key=lambda x: x[0])
    merged = [sorted_intervals[0]]
    for current in sorted_intervals[1:]:
        last = merged[-1]
        if current[0] <= last[1] + 1:
            merged[-1] = (last[0], max(last[1], current[1]))
        else:
            merged.append(current)
    return merged

# ─────────────────────────────────────────────
# 解析 drsa.fasta.out (De novo + RepBase)
# ─────────────────────────────────────────────
def parse_fasta_out(file_path):
    all_intervals_by_chrom = defaultdict(list)
    te_class_data = defaultdict(lambda: defaultdict(list))
    te_class_count = defaultdict(int)
    te_class_entries = defaultdict(set)
    # 详细子类
    te_detail_data = defaultdict(lambda: defaultdict(list))
    te_detail_count = defaultdict(int)
    te_detail_entries = defaultdict(set)
    
    with open(file_path, 'r') as f:
        for _ in range(3): next(f)
        for line in f:
            parts = line.strip().split()
            if len(parts) < 11: continue
            try:
                chrom = parts[4]
                start, end = int(parts[5]), int(parts[6])
                te_class = parts[10]  # class/family, e.g. "LTR/Gypsy"
                if start > end: start, end = end, start
                
                # 大类
                if 'LTR' in te_class:
                    if 'Gypsy' in te_class: cat = 'LTR-Gypsy'
                    elif 'Copia' in te_class: cat = 'LTR-Copia'
                    else: cat = 'LTR-Other'
                elif 'LINE' in te_class: cat = 'LINE'
                elif 'SINE' in te_class: cat = 'SINE'
                elif 'DNA' in te_class: cat = 'DNA'
                else: cat = 'Unknown'
                
                # 子类 (取 class/family 的 "/" 后部分)
                detail = te_class.split('/')[-1] if '/' in te_class else te_class
                
                all_intervals_by_chrom[chrom].append((start, end))
                te_class_data[chrom][cat].append((start, end))
                te_class_count[cat] += 1
                te_class_entries[cat].add((chrom, start, end))
                
                te_detail_data[chrom][(cat, detail)].append((start, end))
                te_detail_count[(cat, detail)] += 1
                te_detail_entries[(cat, detail)].add((chrom, start, end))
            except: continue
    return (all_intervals_by_chrom, te_class_data, te_class_count, te_class_entries,
            te_detail_data, te_detail_count, te_detail_entries)

# ─────────────────────────────────────────────
# 解析 drsa.merged.annot (TE proteins)
# ─────────────────────────────────────────────
def parse_merged_annot(file_path):
    all_intervals_by_chrom = defaultdict(list)
    te_class_data = defaultdict(lambda: defaultdict(list))
    te_class_count = defaultdict(int)
    te_class_entries = defaultdict(set)
    te_detail_data = defaultdict(lambda: defaultdict(list))
    te_detail_count = defaultdict(int)
    te_detail_entries = defaultdict(set)
    
    with open(file_path, 'r') as f:
        next(f)
        for line in f:
            parts = line.strip().split()
            if len(parts) < 9: continue
            try:
                chrom = parts[3]
                start, end = int(parts[4]), int(parts[5])
                te_type = parts[8]  # 第9列 Type
                if start > end: start, end = end, start
                te_upper = te_type.upper()
                
                if 'GYPSY' in te_upper: cat = 'LTR-Gypsy'
                elif 'COPIA' in te_upper or 'SHACOP' in te_upper: cat = 'LTR-Copia'
                elif 'LTR' in te_upper: cat = 'LTR-Other'
                elif 'LINE' in te_upper: cat = 'LINE'
                elif 'SINE' in te_upper: cat = 'SINE'
                elif 'DNA' in te_upper or 'HAT' in te_upper: cat = 'DNA'
                else: cat = 'Unknown'
                
                # 子类归一化: "LTR/Gypsy" -> "Gypsy", "Copia1A-VV" -> "Copia1A-VV"
                if '/' in te_type:
                    detail = te_type.split('/')[-1]
                else:
                    detail = te_type
                
                all_intervals_by_chrom[chrom].append((start, end))
                te_class_data[chrom][cat].append((start, end))
                te_class_count[cat] += 1
                te_class_entries[cat].add((chrom, start, end))
                
                te_detail_data[chrom][(cat, detail)].append((start, end))
                te_detail_count[(cat, detail)] += 1
                te_detail_entries[(cat, detail)].add((chrom, start, end))
            except: continue
    return (all_intervals_by_chrom, te_class_data, te_class_count, te_class_entries,
            te_detail_data, te_detail_count, te_detail_entries)

# ─────────────────────────────────────────────
# 覆盖长度计算
# ─────────────────────────────────────────────
def calc_class_coverage(te_class_data):
    coverage = defaultdict(int)
    for chrom, classes in te_class_data.items():
        for cat, intervals in classes.items():
            merged = merge_intervals(intervals)
            coverage[cat] += sum(e - s + 1 for s, e in merged)
    return coverage

def calc_total_coverage(all_intervals_by_chrom):
    total = 0
    for chrom, intervals in all_intervals_by_chrom.items():
        merged = merge_intervals(intervals)
        total += sum(e - s + 1 for s, e in merged)
    return total

# ─────────────────────────────────────────────
# 生成 HTML
# ─────────────────────────────────────────────
def generate_html(out_html, G, summary_rows, detail_rows, meta):
    """生成美观的 HTML 报告"""
    html = f"""<!DOCTYPE html>
<html lang="zh-CN">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>TE Annotation Summary</title>
<style>
  * {{ margin: 0; padding: 0; box-sizing: border-box; }}
  body {{ font-family: 'Segoe UI', 'Helvetica Neue', Arial, sans-serif; background: #f0f2f5; color: #333; padding: 24px; }}
  .container {{ max-width: 1400px; margin: 0 auto; }}
  h1 {{ text-align: center; color: #1a1a2e; margin-bottom: 8px; font-size: 1.8em; }}
  .subtitle {{ text-align: center; color: #666; margin-bottom: 24px; font-size: 0.95em; }}
  
  /* 概览卡片 */
  .cards {{ display: flex; gap: 16px; margin-bottom: 24px; flex-wrap: wrap; justify-content: center; }}
  .card {{ background: #fff; border-radius: 10px; padding: 18px 24px; min-width: 200px; box-shadow: 0 2px 8px rgba(0,0,0,0.08); text-align: center; }}
  .card .label {{ font-size: 0.85em; color: #888; margin-bottom: 4px; }}
  .card .value {{ font-size: 1.5em; font-weight: 700; color: #1a1a2e; }}
  .card .unit {{ font-size: 0.8em; color: #999; }}
  .card.highlight {{ border-left: 4px solid #4361ee; }}
  
  /* 表格 */
  .section {{ background: #fff; border-radius: 10px; box-shadow: 0 2px 8px rgba(0,0,0,0.08); margin-bottom: 24px; overflow: hidden; }}
  .section-title {{ padding: 14px 20px; background: linear-gradient(135deg, #4361ee, #3a0ca3); color: #fff; font-size: 1.1em; font-weight: 600; }}
  .table-wrap {{ overflow-x: auto; }}
  table {{ width: 100%; border-collapse: collapse; font-size: 0.9em; }}
  th {{ background: #f8f9fc; color: #555; font-weight: 600; padding: 10px 12px; text-align: right; white-space: nowrap; border-bottom: 2px solid #e0e0e0; }}
  th:first-child, th.cat {{ text-align: left; }}
  td {{ padding: 9px 12px; text-align: right; border-bottom: 1px solid #f0f0f0; }}
  td:first-child {{ text-align: left; font-weight: 500; }}
  tr:hover {{ background: #f8f9ff; }}
  tr.sub td:first-child {{ padding-left: 28px; color: #555; font-weight: 400; }}
  tr.total td {{ font-weight: 700; background: #f0f4ff; border-top: 2px solid #4361ee; }}
  tr.ltr-total td {{ font-weight: 600; background: #fafbff; }}
  
  .pct {{ color: #888; font-size: 0.85em; }}
  .dedup-info {{ color: #e63946; font-size: 0.8em; }}
  
  /* 脚注 */
  .footer {{ text-align: center; color: #aaa; font-size: 0.8em; margin-top: 16px; }}
</style>
</head>
<body>
<div class="container">
  <h1>🌿 Transposable Element Annotation Summary</h1>
  <div class="subtitle">Genome: {meta['genome']} &nbsp;|&nbsp; Length: {G:,} bp &nbsp;|&nbsp; TE proteins: {meta['te_proteins']} &nbsp;|&nbsp; De novo + RepBase: {meta['denovo']}</div>

  <div class="cards">
    <div class="card highlight">
      <div class="label">Genome Length</div>
      <div class="value">{G/1e6:.1f}<span class="unit"> Mb</span></div>
    </div>
    <div class="card">
      <div class="label">TE Coverage</div>
      <div class="value">{meta['total_cov']/1e6:.1f}<span class="unit"> Mb</span></div>
    </div>
    <div class="card">
      <div class="label">TE Percentage</div>
      <div class="value">{meta['total_cov']/G*100:.2f}<span class="unit"> %</span></div>
    </div>
    <div class="card">
      <div class="label">Total Entries</div>
      <div class="value">{meta['total_cnt']:,}</div>
    </div>
    <div class="card">
      <div class="label">Dedup Entries</div>
      <div class="value">{meta['total_cnt_dedup']:,}</div>
    </div>
  </div>

  <div class="section">
    <div class="section-title">📊 TE Classification Summary</div>
    <div class="table-wrap">
      <table>
        <thead>
          <tr>
            <th class="cat" rowspan="2">Type</th>
            <th colspan="3">TE proteins</th>
            <th colspan="3">De novo + RepBase</th>
            <th colspan="4">Combined TEs</th>
          </tr>
          <tr>
            <th>Count</th><th>Length (bp)</th><th>%</th>
            <th>Count</th><th>Length (bp)</th><th>%</th>
            <th>Count (raw)</th><th>Count (dedup)</th><th>Length (bp)</th><th>%</th>
          </tr>
        </thead>
        <tbody>
"""
    for row in summary_rows:
        cls = row.get('cls', '')
        name = row['name']
        indent = '  ' if row.get('sub') else ''
        html += f'          <tr class="{cls}">\n'
        html += f'            <td>{indent}{name}</td>\n'
        for val in ['c2', 'l2', 'p2', 'c1', 'l1', 'p1', 'cm_raw', 'cm', 'lm', 'pm']:
            v = row[val]
            if val.startswith('p'):
                html += f'            <td class="pct">{v:.2f}</td>\n'
            elif val.startswith('c') or val.startswith('l'):
                html += f'            <td>{v:,}</td>\n'
            else:
                html += f'            <td>{v:,}</td>\n'
        html += '          </tr>\n'

    html += """        </tbody>
      </table>
    </div>
  </div>

  <div class="section">
    <div class="section-title">🔬 Detailed TE Subtype Statistics</div>
    <div class="table-wrap">
      <table>
        <thead>
          <tr>
            <th class="cat">Category</th>
            <th class="cat">Subtype</th>
            <th>TE proteins<br>Count</th><th>TE proteins<br>Length (bp)</th>
            <th>De novo+RB<br>Count</th><th>De novo+RB<br>Length (bp)</th>
            <th>Combined<br>Count (raw)</th><th>Combined<br>Count (dedup)</th><th>Combined<br>Length (bp)</th>
          </tr>
        </thead>
        <tbody>
"""
    prev_cat = None
    for row in detail_rows:
        cat = row['cat']
        detail = row['detail']
        # LTR 大类汇总行样式
        if detail == '(All LTR)':
            html += f'          <tr class="ltr-total">\n'
            html += f'            <td><b>LTR</b></td>\n'
            html += f'            <td style="text-align:left"><b>(All LTR)</b></td>\n'
        else:
            cat_cell = f'<td><b>{cat}</b></td>' if cat != prev_cat else '<td></td>'
            html += f'          <tr>\n'
            html += f'            {cat_cell}\n'
            html += f'            <td style="text-align:left">{detail}</td>\n'
        prev_cat = cat
        for val in ['c2', 'l2', 'c1', 'l1', 'cm_raw', 'cm', 'lm']:
            html += f'            <td>{row[val]:,}</td>\n'
        html += '          </tr>\n'

    html += """        </tbody>
      </table>
    </div>
  </div>

  <div class="footer">Generated by analyze_te.py</div>
</div>
</body>
</html>"""
    
    with open(out_html, 'w', encoding='utf-8') as f:
        f.write(html)

# ─────────────────────────────────────────────
# 主函数
# ─────────────────────────────────────────────
def main():
    parser = argparse.ArgumentParser(description='TE注释统计 - 标准格式输出')
    parser.add_argument('te_proteins', help='TE proteins文件 (WUBlastX结果)')
    parser.add_argument('de_novo_repbase', help='De novo + RepBase文件 (RepeatMasker结果)')
    parser.add_argument('genome_length', type=int, help='基因组长度 (bp)')
    parser.add_argument('-o', '--output', default=None, help='输出文件前缀')
    args = parser.parse_args()

    file2 = args.te_proteins
    file1 = args.de_novo_repbase
    G = args.genome_length

    if args.output:
        out_prefix = args.output
    else:
        out_prefix = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'TE_summary_table')
    
    out_txt = out_prefix + '.txt'
    out_tsv = out_prefix + '.tsv'
    out_html = out_prefix + '.html'
    out_detail_txt = out_prefix + '_detail.txt'
    out_detail_tsv = out_prefix + '_detail.tsv'

    # ── 解析 ──
    print(f"TE proteins:     {file2}")
    print(f"De novo+RepBase: {file1}")
    print(f"基因组长度:      {G:,} bp")
    print()

    print("正在解析文件...")
    (all1, cls1, cnt1, ent1,
     det1_data, det1_cnt, det1_ent) = parse_fasta_out(file1)
    (all2, cls2, cnt2, ent2,
     det2_data, det2_cnt, det2_ent) = parse_merged_annot(file2)

    cov1 = calc_class_coverage(cls1)
    cov2 = calc_class_coverage(cls2)
    total1 = calc_total_coverage(all1)
    total2 = calc_total_coverage(all2)

    # ── 合并 ──
    print("正在合并数据集...")
    all_m = defaultdict(list)
    for c, ivs in all1.items(): all_m[c].extend(ivs)
    for c, ivs in all2.items(): all_m[c].extend(ivs)
    cls_m = defaultdict(lambda: defaultdict(list))
    for c, classes in cls1.items():
        for t, ivs in classes.items(): cls_m[c][t].extend(ivs)
    for c, classes in cls2.items():
        for t, ivs in classes.items(): cls_m[c][t].extend(ivs)
    cov_m = calc_class_coverage(cls_m)
    total_m = calc_total_coverage(all_m)

    # 合并子类数据
    det_m_data = defaultdict(lambda: defaultdict(list))
    for c, dets in det1_data.items():
        for k, ivs in dets.items(): det_m_data[c][k].extend(ivs)
    for c, dets in det2_data.items():
        for k, ivs in dets.items(): det_m_data[c][k].extend(ivs)
    det_m_cov = defaultdict(int)
    for c, dets in det_m_data.items():
        for k, ivs in dets.items():
            merged = merge_intervals(ivs)
            det_m_cov[k] += sum(e - s + 1 for s, e in merged)
    det_m_cnt_raw = defaultdict(int)
    det_m_cnt = defaultdict(int)
    for k in set(list(det1_cnt.keys()) + list(det2_cnt.keys())):
        det_m_cnt_raw[k] = det1_cnt.get(k, 0) + det2_cnt.get(k, 0)
        combined = det1_ent.get(k, set()) | det2_ent.get(k, set())
        det_m_cnt[k] = len(combined)

    # Combined count 去重
    cnt_m_raw = defaultdict(int)
    cnt_m = defaultdict(int)
    for cat in set(list(ent1.keys()) + list(ent2.keys())):
        cnt_m_raw[cat] = cnt1.get(cat, 0) + cnt2.get(cat, 0)
        combined_entries = ent1.get(cat, set()) | ent2.get(cat, set())
        cnt_m[cat] = len(combined_entries)

    rows = ['DNA', 'LINE', 'SINE', 'LTR', 'LTR-Gypsy', 'LTR-Copia', 'Other', 'Unknown']

    def ltr_cnt(d): return sum(d.get(c, 0) for c in ['LTR-Gypsy', 'LTR-Copia', 'LTR-Other'])
    def ltr_cov(d): return sum(d.get(c, 0) for c in ['LTR-Gypsy', 'LTR-Copia', 'LTR-Other'])

    def get_row_data(row):
        if row == 'LTR':
            return (ltr_cnt(cnt2), ltr_cov(cov2),
                    ltr_cnt(cnt1), ltr_cov(cov1),
                    ltr_cnt(cnt_m_raw), ltr_cnt(cnt_m), ltr_cov(cov_m))
        elif row == 'Other':
            return (0, 0,
                    cnt1.get('Unknown', 0), cov1.get('Unknown', 0),
                    cnt_m_raw.get('Unknown', 0), cnt_m.get('Unknown', 0), cov_m.get('Unknown', 0))
        elif row == 'Unknown':
            return (0, 0, 0, 0, 0, 0, 0)
        else:
            return (cnt2.get(row, 0), cov2.get(row, 0),
                    cnt1.get(row, 0), cov1.get(row, 0),
                    cnt_m_raw.get(row, 0), cnt_m.get(row, 0), cov_m.get(row, 0))

    # ── TXT 摘要表 ──
    with open(out_txt, 'w', encoding='utf-8') as f:
        f.write(f"{'Type':<15}{'TE proteins':<40}{'De novo + repbase':<40}{'Combined TEs':<52}\n")
        f.write(f"{'':15}{'Count':>12}{'Length (Bp)':>18}{'%':>8}{'Count':>12}{'Length (Bp)':>18}{'%':>8}{'Count (raw)':>16}{'Count (dedup)':>16}{'Length (Bp)':>18}{'%':>8}\n")
        f.write("-" * 147 + "\n")
        for row in rows:
            c2, l2, c1, l1, cm_raw, cm, lm = get_row_data(row)
            p2, p1, pm = l2/G*100, l1/G*100, lm/G*100
            indent = "  " if row in ['LTR-Gypsy', 'LTR-Copia'] else ""
            f.write(f"{indent}{row:<13}{c2:>12,}{l2:>18,}{p2:>8.2f}{c1:>12,}{l1:>18,}{p1:>8.2f}{cm_raw:>16,}{cm:>16,}{lm:>18,}{pm:>8.2f}\n")
        f.write("-" * 147 + "\n")
        tc2, tl2 = sum(cnt2.values()), total2
        tc1, tl1 = sum(cnt1.values()), total1
        tcm_raw = sum(cnt_m_raw.values())
        tcm, tlm = sum(cnt_m.values()), total_m
        f.write(f"{'Total':<15}{tc2:>12,}{tl2:>18,}{tl2/G*100:>8.2f}{tc1:>12,}{tl1:>18,}{tl1/G*100:>8.2f}{tcm_raw:>16,}{tcm:>16,}{tlm:>18,}{tlm/G*100:>8.2f}\n")

    # ── TSV 摘要表 ──
    with open(out_tsv, 'w', encoding='utf-8') as f:
        f.write("Type\tTE proteins_Count\tTE proteins_Length(Bp)\tTE proteins_%\tDe novo + repbase_Count\tDe novo + repbase_Length(Bp)\tDe novo + repbase_%\tCombined_Count(raw)\tCombined_Count(dedup)\tCombined_Length(Bp)\tCombined_%\n")
        for row in rows:
            c2, l2, c1, l1, cm_raw, cm, lm = get_row_data(row)
            f.write(f"{row}\t{c2}\t{l2}\t{l2/G*100:.2f}\t{c1}\t{l1}\t{l1/G*100:.2f}\t{cm_raw}\t{cm}\t{lm}\t{lm/G*100:.2f}\n")
        f.write(f"Total\t{sum(cnt2.values())}\t{total2}\t{total2/G*100:.2f}\t{sum(cnt1.values())}\t{total1}\t{total1/G*100:.2f}\t{sum(cnt_m_raw.values())}\t{sum(cnt_m.values())}\t{total_m}\t{total_m/G*100:.2f}\n")

    # ── 详细子类统计 ──
    # 收集所有子类并按大类排序
    all_details = sorted(set(list(det1_cnt.keys()) + list(det2_cnt.keys())), key=lambda x: (x[0], -det_m_cov.get(x, 0)))
    
    cat_order = ['DNA', 'LINE', 'SINE', 'LTR', 'LTR-Gypsy', 'LTR-Copia', 'LTR-Other', 'Other', 'Unknown']
    ltr_sub_cats = ['LTR-Gypsy', 'LTR-Copia', 'LTR-Other']
    
    with open(out_detail_txt, 'w', encoding='utf-8') as f:
        f.write(f"{'Category':<15}{'Subtype':<30}{'TE proteins':>15}{'':>15}{'De novo+RB':>15}{'':>15}{'Combined(raw)':>15}{'Combined(dedup)':>17}{'Length(bp)':>15}\n")
        f.write(f"{'':15}{'':30}{'Count':>15}{'Length(bp)':>15}{'Count':>15}{'Length(bp)':>15}{'Count':>15}{'Count':>17}{'':>15}\n")
        f.write("-" * 154 + "\n")
        for cat in cat_order:
            # LTR 大类汇总行
            if cat == 'LTR':
                ltr_c2 = ltr_cnt(cnt2)
                ltr_l2 = ltr_cov(cov2)
                ltr_c1 = ltr_cnt(cnt1)
                ltr_l1 = ltr_cov(cov1)
                ltr_cm_raw = ltr_cnt(cnt_m_raw)
                ltr_cm = ltr_cnt(cnt_m)
                ltr_lm = ltr_cov(cov_m)
                f.write(f"{'LTR':<15}{'(All LTR)':<30}{ltr_c2:>15,}{ltr_l2:>15,}{ltr_c1:>15,}{ltr_l1:>15,}{ltr_cm_raw:>15,}{ltr_cm:>17,}{ltr_lm:>15,}\n")
                f.write("-" * 154 + "\n")
                continue
            # Unknown 在摘要表中全为0，跳过
            if cat == 'Unknown':
                continue
            # Other 映射到 Unknown
            detail_cat = 'Unknown' if cat == 'Other' else cat
            subtypes = [(k, det_m_cov.get(k, 0)) for k in all_details if k[0] == detail_cat]
            subtypes.sort(key=lambda x: -x[1])
            for (c, detail), cov in subtypes:
                c2 = det2_cnt.get((c, detail), 0)
                l2 = 0  # 需要单独计算
                for chrom, dets in det2_data.items():
                    if (c, detail) in dets:
                        merged = merge_intervals(dets[(c, detail)])
                        l2 += sum(e - s + 1 for s, e in merged)
                c1 = det1_cnt.get((c, detail), 0)
                l1 = 0
                for chrom, dets in det1_data.items():
                    if (c, detail) in dets:
                        merged = merge_intervals(dets[(c, detail)])
                        l1 += sum(e - s + 1 for s, e in merged)
                cm_raw = det_m_cnt_raw.get((c, detail), 0)
                cm = det_m_cnt.get((c, detail), 0)
                lm = det_m_cov.get((c, detail), 0)
                # 输出时使用 cat (可能是 "Other")
                f.write(f"{cat:<15}{detail:<30}{c2:>15,}{l2:>15,}{c1:>15,}{l1:>15,}{cm_raw:>15,}{cm:>17,}{lm:>15,}\n")
            if subtypes:
                # 小计
                st_c2 = sum(det2_cnt.get((c, d), 0) for c2, (c, d) in [(0, s[0]) for s in subtypes])
                st_l2 = sum(sum(sum(e-s+1 for s,e in merge_intervals(det2_data[chrom].get(s[0],[]))) for chrom in det2_data) for s in subtypes)
                st_c1 = sum(det1_cnt.get(s[0], 0) for s in subtypes)
                st_l1 = sum(sum(sum(e-s+1 for s,e in merge_intervals(det1_data[chrom].get(s[0],[]))) for chrom in det1_data) for s in subtypes)
                st_cm_raw = sum(det_m_cnt_raw.get(s[0], 0) for s in subtypes)
                st_cm = sum(det_m_cnt.get(s[0], 0) for s in subtypes)
                st_lm = sum(det_m_cov.get(s[0], 0) for s in subtypes)
                f.write(f"{'':15}{'--- Subtotal ---':<30}{st_c2:>15,}{st_l2:>15,}{st_c1:>15,}{st_l1:>15,}{st_cm_raw:>15,}{st_cm:>17,}{st_lm:>15,}\n")
                f.write("-" * 154 + "\n")

    # TSV detail
    with open(out_detail_tsv, 'w', encoding='utf-8') as f:
        f.write("Category\tSubtype\tTE proteins_Count\tTE proteins_Length(bp)\tDe novo+RB_Count\tDe novo+RB_Length(bp)\tCombined_Count(raw)\tCombined_Count(dedup)\tCombined_Length(bp)\n")
        for cat in cat_order:
            # LTR 大类汇总行
            if cat == 'LTR':
                ltr_c2 = ltr_cnt(cnt2)
                ltr_l2 = ltr_cov(cov2)
                ltr_c1 = ltr_cnt(cnt1)
                ltr_l1 = ltr_cov(cov1)
                ltr_cm_raw = ltr_cnt(cnt_m_raw)
                ltr_cm = ltr_cnt(cnt_m)
                ltr_lm = ltr_cov(cov_m)
                f.write(f"LTR\t(All LTR)\t{ltr_c2}\t{ltr_l2}\t{ltr_c1}\t{ltr_l1}\t{ltr_cm_raw}\t{ltr_cm}\t{ltr_lm}\n")
                continue
            # Unknown 在摘要表中全为0，跳过
            if cat == 'Unknown':
                continue
            # Other 映射到 Unknown
            detail_cat = 'Unknown' if cat == 'Other' else cat
            subtypes = [(k, det_m_cov.get(k, 0)) for k in all_details if k[0] == detail_cat]
            subtypes.sort(key=lambda x: -x[1])
            for (c, detail), cov in subtypes:
                c2 = det2_cnt.get((c, detail), 0)
                l2 = sum(sum(e-s+1 for s,e in merge_intervals(det2_data[chrom].get((c,detail),[]))) for chrom in det2_data)
                c1 = det1_cnt.get((c, detail), 0)
                l1 = sum(sum(e-s+1 for s,e in merge_intervals(det1_data[chrom].get((c,detail),[]))) for chrom in det1_data)
                cm_raw = det_m_cnt_raw.get((c, detail), 0)
                cm = det_m_cnt.get((c, detail), 0)
                lm = det_m_cov.get((c, detail), 0)
                # 输出时使用 cat (可能是 "Other")
                f.write(f"{cat}\t{detail}\t{c2}\t{l2}\t{c1}\t{l1}\t{cm_raw}\t{cm}\t{lm}\n")

    # ── HTML ──
    summary_rows = []
    for row in rows:
        c2, l2, c1, l1, cm_raw, cm, lm = get_row_data(row)
        cls = ''
        if row in ['LTR-Gypsy', 'LTR-Copia']: cls = 'sub'
        if row == 'LTR': cls = 'ltr-total'
        summary_rows.append({
            'name': row, 'cls': cls, 'sub': row in ['LTR-Gypsy', 'LTR-Copia'],
            'c2': c2, 'l2': l2, 'p2': l2/G*100,
            'c1': c1, 'l1': l1, 'p1': l1/G*100,
            'cm_raw': cm_raw, 'cm': cm, 'lm': lm, 'pm': lm/G*100
        })
    # Total
    summary_rows.append({
        'name': 'Total', 'cls': 'total', 'sub': False,
        'c2': sum(cnt2.values()), 'l2': total2, 'p2': total2/G*100,
        'c1': sum(cnt1.values()), 'l1': total1, 'p1': total1/G*100,
        'cm_raw': sum(cnt_m_raw.values()), 'cm': sum(cnt_m.values()),
        'lm': total_m, 'pm': total_m/G*100
    })

    # 详细子类 HTML 行
    detail_rows_html = []
    for cat in cat_order:
        # LTR 大类汇总行
        if cat == 'LTR':
            detail_rows_html.append({
                'cat': 'LTR', 'detail': '(All LTR)',
                'c2': ltr_cnt(cnt2), 'l2': ltr_cov(cov2),
                'c1': ltr_cnt(cnt1), 'l1': ltr_cov(cov1),
                'cm_raw': ltr_cnt(cnt_m_raw), 'cm': ltr_cnt(cnt_m),
                'lm': ltr_cov(cov_m)
            })
            continue
        # Unknown 在摘要表中全为0，跳过
        if cat == 'Unknown':
            continue
        # Other 映射到 Unknown
        detail_cat = 'Unknown' if cat == 'Other' else cat
        subtypes = [(k, det_m_cov.get(k, 0)) for k in all_details if k[0] == detail_cat]
        subtypes.sort(key=lambda x: -x[1])
        for (c, detail), cov in subtypes:
            c2 = det2_cnt.get((c, detail), 0)
            l2 = sum(sum(e-s+1 for s,e in merge_intervals(det2_data[chrom].get((c,detail),[]))) for chrom in det2_data)
            c1 = det1_cnt.get((c, detail), 0)
            l1 = sum(sum(e-s+1 for s,e in merge_intervals(det1_data[chrom].get((c,detail),[]))) for chrom in det1_data)
            detail_rows_html.append({
                'cat': cat, 'detail': detail,
                'c2': c2, 'l2': l2, 'c1': c1, 'l1': l1,
                'cm_raw': det_m_cnt_raw.get((c, detail), 0),
                'cm': det_m_cnt.get((c, detail), 0),
                'lm': det_m_cov.get((c, detail), 0)
            })

    meta = {
        'genome': os.path.basename(file1).replace('.fasta.out', ''),
        'te_proteins': os.path.basename(file2),
        'denovo': os.path.basename(file1),
        'total_cov': total_m,
        'total_cnt': sum(cnt_m_raw.values()),
        'total_cnt_dedup': sum(cnt_m.values())
    }
    generate_html(out_html, G, summary_rows, detail_rows_html, meta)

    # ── 终端打印 ──
    print()
    print("=" * 147)
    print(f"{'Type':<15}{'TE proteins':<40}{'De novo + repbase':<40}{'Combined TEs':<52}")
    print(f"{'':15}{'Count':>12}{'Length (Bp)':>18}{'%':>8}{'Count':>12}{'Length (Bp)':>18}{'%':>8}{'Count (raw)':>16}{'Count (dedup)':>16}{'Length (Bp)':>18}{'%':>8}")
    print("-" * 147)
    for row in rows:
        c2, l2, c1, l1, cm_raw, cm, lm = get_row_data(row)
        p2, p1, pm = l2/G*100, l1/G*100, lm/G*100
        indent = "  " if row in ['LTR-Gypsy', 'LTR-Copia'] else ""
        print(f"{indent}{row:<13}{c2:>12,}{l2:>18,}{p2:>8.2f}{c1:>12,}{l1:>18,}{p1:>8.2f}{cm_raw:>16,}{cm:>16,}{lm:>18,}{pm:>8.2f}")
    print("-" * 147)
    tc2, tl2 = sum(cnt2.values()), total2
    tc1, tl1 = sum(cnt1.values()), total1
    tcm_raw = sum(cnt_m_raw.values())
    tcm, tlm = sum(cnt_m.values()), total_m
    print(f"{'Total':<15}{tc2:>12,}{tl2:>18,}{tl2/G*100:>8.2f}{tc1:>12,}{tl1:>18,}{tl1/G*100:>8.2f}{tcm_raw:>16,}{tcm:>16,}{tlm:>18,}{tlm/G*100:>8.2f}")
    print("=" * 147)

    print(f"\n✅ 已生成:")
    print(f"   摘要: {out_txt}")
    print(f"   摘要: {out_tsv}")
    print(f"   详情: {out_detail_txt}")
    print(f"   详情: {out_detail_tsv}")
    print(f"   HTML: {out_html}")

if __name__ == "__main__":
    main()