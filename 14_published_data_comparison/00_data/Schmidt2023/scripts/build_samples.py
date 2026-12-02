import sys, re
import pandas as pd
sys.stdout.reconfigure(errors='replace')
W = 'C:/Users/shellye/AppData/Local/Temp/6/claude/92aebe816911a6d9/85d942e2-d269-45ca-8c1a-1593a39be624/scratchpad'
D = 'D:/Users/Shelly/RNA sequencing Exp 114/14_published_data_comparison/00_data'
COLS = ['sample', 'population', 'day', 'condition', 'replicate', 'our_group', 'role', 'notes']


def expr_cols(k):
    with open(f'{D}/{k}/expr.tsv', encoding='utf-8') as f:
        h = f.readline().rstrip('\n').split('\t')
    return [c for c in h if c not in ('gene', 'gene_id')]


def finish(k, rows):
    df = pd.DataFrame(rows, columns=COLS)
    cols = expr_cols(k)
    assert list(df['sample']) == cols or set(df['sample']) == set(cols), k
    df = df.set_index('sample').loc[cols].reset_index()
    # replicate = running index within population (+condition)
    df['replicate'] = df.groupby(['population', 'condition']).cumcount() + 1
    for c in ('population', 'condition', 'notes'):
        df[c] = df[c].astype(str).str.replace('"', "'", regex=False)
    df.to_csv(f'{D}/{k}/samples.tsv', sep='\t', index=False)
    print(k, len(df))
    print(df.groupby(['population', 'day', 'condition', 'our_group', 'role'], dropna=False, sort=False).size().to_string())
    print()


# ---------------- Hofbauer2021 ----------------
m = pd.read_csv(f'{W}/meta/Hofbauer2021.tsv', sep='\t', dtype=str).fillna('')
m['sample'] = m['supplementary_file_1'].str.extract(r'/(GSM\d+_[^/]+)_counts\.tsv\.gz$')[0]
m['grp'] = m['title'].str.replace(r' \[.*', '', regex=True).str.replace(r'-(quantseq|smartseq)$', '', regex=True)
m['lib'] = m['characteristics_ch1_3'].str.replace('sequencing type: ', '')
rows = []
for _, r in m.iterrows():
    g, src, lib = r['grp'], r['source_name_ch1'], r['lib']
    libn = "QuantSeq 3' (FWD)" if lib == 'quant-seq' else 'Smart-seq2 (full-length, 400 sorted cells)'
    line = 'WTC' if 'WTC' in src else ('H9' if 'H9' in src else ('HCMEC (primary)' if 'HCMEC' in src else ''))
    day, cond, grp, role, extra = '', '', 'none', 'other', ''
    mt = re.match(r'Cardiac organoid timecourse Day (-?[\d.]+)(?: CHIR(\d))?', g)
    if mt:
        day = mt.group(1)
        chir = mt.group(2)
        stage = re.search(r'\((.*?)(?:,|\))', src).group(1)
        cond = f'CHIR99021 {chir} uM' if chir else ('2D hPSC (before aggregation)' if day == '-1' else '3D aggregated hPSC (before induction)')
        pop = f'Cardioid time course d{day}' + (f' CHIR{chir}' if chir else '') + f' ({stage})'
        d = float(day)
        if d <= 0:
            grp, role = 'hPSC', 'reference'
            if d == 0:
                extra = 'Day-0 3D aggregates collected before CHIR induction; source file names carry the arm label (C4/C8) of the time course they belong to.'
        elif d in (1.5, 2.5):
            grp, role = 'LPM', 'match'
            extra = ('Mesoderm induction (FLyAB + CHIR, 36-40 h).' if d == 1.5 else
                     'Paper calls d2.5 "cardiac mesoderm"; ~1 day in BFIIWPRa medium that contains 0.5 uM retinoic acid + IWP2; borderline LPM/LPM+RA.')
        elif 3 <= d <= 5.5:
            grp, role = 'CV', 'match'
            extra = ('Cardiac mesoderm stage; paper: FHF-like signature (HAND1+, TBX5+, NKX2-5+, TBX1-). CAVEAT: BFIIWPRa cardiac-mesoderm medium (d1.5-5.5) contains 0.5 uM retinoic acid.')
            extra += (' CHIR 8 uM = high-WNT, cavity-forming, BMP targets HAND1/IRX3 up.' if chir == '8' else
                      ' CHIR 4 uM = low-WNT, endothelial genes (VEGFA, ETV2, TAL1, LMO2, PECAM1) up.')
        else:
            extra = 'Post-progenitor stage (CM specification / maintenance).'
    elif g.startswith('Pluripotent Stem Cells_H9') or g.startswith('induced_Pluripotent'):
        pop, day, cond, grp, role = ('hPSC H9' if 'H9' in g else 'hiPSC WTC'), '0', 'undifferentiated', 'hPSC', 'reference'
    elif g.startswith('Epicardium_mesoderm_induction'):
        pop, day, cond, grp, role = 'Epicardium protocol: mesoderm induction', '1.5', 'FGF2/LY/BMP4/CHIR 1.5 uM (no Activin)', 'LPM', 'match'
        extra = 'Day not given in GEO; inferred from protocol (36-40 h induction).'
    elif g.startswith('Epicardium_cardiac_mesoderm'):
        pop, day, cond, grp, role = 'Epicardium protocol: cardiac mesoderm', '3.5', 'BMP4/FGF2/IWR-1 + 1 uM retinoic acid (2 days)', 'pSp-LPM', 'match'
        extra = 'Day not given in GEO; inferred from protocol (36-40 h induction + 2 days). RA-treated cardiac mesoderm en route to (pro)epicardium.'
    elif g.startswith('Epicardium_Day9'):
        pop, day, cond = 'Epicardium d9 (2D)', '9', 'BMP4 + retinoic acid'
    elif g.startswith('2D_replated_Epicardium'):
        pop, day, cond = 'Replated epicardium (2D, passaged)', '', 'CDM-SBI maintenance'
    elif g.startswith('3D_aggregated_epicardium'):
        pop, day, cond = '3D aggregated epicardium', '', 'd8.5 epicardium aggregated, +2 d, +1 week'
    elif g.startswith('2D_Anterior endothelial'):
        pop, day, cond = '2D anterior (cardiac-mesoderm-derived) endothelial cells', '', 'VEGF + forskolin'
    elif g.startswith('3D GFP+ Cardiomyocytes'):
        pop, day, cond = 'Sorted MYL7-GFP+ CMs from CM+EC cardioid', '7.5', 'VEGF from cardiac mesoderm on'
    elif g.startswith('3D Tomato+ Endothelial'):
        pop, day, cond = 'Sorted CDH5-Tomato+ ECs from CM+EC cardioid', '7.5', 'VEGF from cardiac mesoderm on'
    elif g.startswith('3D GFP-/Tomato-'):
        pop, day, cond = 'Sorted GFP-/Tomato- cells from CM+EC cardioid', '7.5', 'VEGF from cardiac mesoderm on'
    elif g.startswith('2D Human cardiac microvascular'):
        pop, day, cond = 'HCMEC (primary adult cardiac microvascular ECs)', '', 'commercial primary cells'
    elif g.startswith('2D_Cardiomyocytes_Day 27'):
        pop, day, cond = '2D cardiomyocytes d27', '27', '2D differentiation'
    elif g.startswith('3D_Assembled_Cardiomyocytes'):
        pop, day, cond = '3D assembled (aggregated) CMs d27', '27', 'd21 CMs re-aggregated'
    elif g.startswith('3D_Cardiac_Organoid'):
        mo = re.match(r'3D_Cardiac_Organoid_(CMEC|CM)_Day([\d.]+)(_\+Sunitinib)?', g)
        typ, day, sun = mo.group(1), mo.group(2), mo.group(3)
        pop = f'Cardioid ({"CM+EC" if typ == "CMEC" else "CM only"}) d{day}'
        cond = ('VEGF from cardiac mesoderm on' if typ == 'CMEC' else 'standard') + (' + Sunitinib 100 ng/ml' if sun else '')
    else:
        raise ValueError(g)
    notes = f'library={libn}; line={line}; GEO={r["geo_accession"]}; GEO title="{r["title"]}"' + (f'; {extra}' if extra else '')
    rows.append([r['sample'], pop, day, cond, '', grp, role, notes])
finish('Hofbauer2021', rows)

# ---------------- Schmidt2023 ----------------
cm = pd.read_csv(f'{W}/meta/Schmidt2023_colmap.tsv', sep='\t', dtype=str)
desc = {'LV': 'LV / FHF protocol', 'SHF': 'SHF mesoderm induction (shared by aSHF/RV/OFT and Atria arms)', 'AVC': 'AVC protocol (pSHF-derived)',
        'aSHF': 'aSHF progenitors (RV/OFT arm)', 'RV': 'RV (aSHF-derived)', 'OFT': 'OFT (aSHF-derived, no RA)',
        'Atria': 'Atria (pSHF; RA from patterning stage 1)', 'pluri': 'hiPSC WTC'}
rows = []
for _, r in cm.iterrows():
    s = r['sample']
    if s.startswith('pluri'):
        pop, day, grp, role, cond = 'hiPSC WTC', '0', 'hPSC', 'reference', 'undifferentiated'
        extra = ''
    else:
        arm, d = re.match(r'(\w+?)_d([\d.]+)_R\d', s).groups()
        pop, day = desc[arm], d
        cond = {'Atria': 'retinoic acid from patterning stage 1 (d1.5)', 'OFT': 'no RA at patterning stage 2', 'RV': 'higher RA at patterning stage 2',
                'aSHF': 'WNT + TGF-beta inhibition at patterning stage 1', 'LV': 'FHF conditions (Hofbauer 2021 LV cardioid)',
                'AVC': 'pSHF patterning (RA) + BMP4 after intermediate-Activin/low-WNT induction (doses not given in preprint)', 'SHF': 'SHF mesoderm induction'}[arm]
        dd = float(d); grp, role, extra = 'none', 'other', ''
        if dd == 1.5:
            cond = 'mesoderm induction (FLyAB + CHIR; arm-specific Activin/CHIR doses)'
            grp, role = 'LPM', 'match'
            extra = 'Mesoderm induction stage (d1.5).'
        elif 3 <= dd <= 5.5:
            if arm == 'LV':
                grp, role = 'CV', 'match'
                extra = 'FHF/LV progenitors; FHF medium per Hofbauer 2021 contains low (0.5 uM) RA; a/pSHF arms get higher RA.'
            elif arm == 'Atria':
                grp, role = 'pSp-LPM', 'match'
                extra = 'pSHF progenitors (HOXB1, HOXA1, FOXF1, TBX5) made with RA.'
            elif arm == 'AVC':
                extra = 'pSHF-derived (RA + BMP4), keeps pSHF signature (HOXB1/FOXF1/TBX5) at d3.5; possible secondary candidate for pSp-LPM, left unmapped (conservative).'
            else:
                extra = 'aSHF lineage (TBX1/FOXC2/SIX1); no matching group.'
        else:
            extra = 'Cardioid / CM stage.'
    notes = f'QuantSeq 3\' (UMI); line=WTC; WT; GEO={r["gsm"]}; source column={r["column_in_source"]}' + (f'; {extra}' if extra else '')
    if s == 'OFT_d5.5_R1':
        notes += '; GEO title has typo "4OFT_d5.5_R1"'
    rows.append([s, pop, day, cond, '', grp, role, notes])
finish('Schmidt2023', rows)

# ---------------- Okubo2021 ----------------
rows = []
for s in expr_cols('Okubo2021'):
    if s.startswith('Day0_'):
        r = [s, 'hiPSC 409B2 triple reporter (d0)', '0', 'undifferentiated', '', 'hPSC', 'reference', '']
    elif s.startswith('Day1_'):
        r = [s, 'EB d1', '1', 'ventricular protocol (BMP4 + Activin A + bFGF)', '', 'none', 'other', 'Day 1 primitive-streak/mesendoderm stage, earlier than our LPM window.']
    elif s.startswith('Day3_'):
        r = [s, 'EB d3 (mesodermal stage)', '3', 'ventricular protocol', '', 'CV', 'match', 'Unsorted EB; paper: d3 = mesodermal stage, HAND1-mCherry first detected; borderline LPM/CV.']
    elif s.startswith('Day5_mCherry_Positive'):
        r = [s, 'd5 HAND1-mCherry+ (CPC)', '5', 'ventricular protocol; sorted HAND1+', '', 'CV', 'match', 'Paper: HAND1+ d5 cells = cardiac progenitors (NKX2-5, TBX5, TBX20, ISL1 higher; PDGFRA+, CD13+).']
    elif s.startswith('Day5_mCherry_Negative'):
        r = [s, 'd5 HAND1-mCherry-', '5', 'ventricular protocol; sorted HAND1-', '', 'none', 'other', 'Paper: C-KIT+ (hematopoietic/vascular-like), do not become cardiac.']
    elif s.startswith('Day9_iRFP_Positive'):
        r = [s, 'd9 MYH6-iRFP670+ (CM)', '9', 'ventricular protocol; sorted', '', 'none', 'other', '']
    elif s.startswith('Day9_iRFP_Negative'):
        r = [s, 'd9 MYH6-iRFP670- (non-CM)', '9', 'ventricular protocol; sorted', '', 'none', 'other', '']
    elif s.startswith('Day20_Atrial'):
        r = [s, 'd20 atrial CM (iRFP670+ HAND1- HAND2+)', '20', 'atrial protocol (0.5 uM RA on d3); sorted', '', 'none', 'other',
             'COLUMN FROM A DIFFERENT FILE (GSE156394_day20_Ventricular_Atrial_populations): separate DESeq2 normalization, not on the same scale as other columns; NA for genes absent from that file.']
    elif s.startswith('Day20_'):
        mc, eg = re.match(r'Day20_mCherry([+-])EGFP([+-])_\d', s).groups()
        r = [s, f'd20 ventricular CM iRFP670+ HAND1{mc} HAND2{eg}', '20', 'ventricular protocol; sorted', '', 'none', 'other', '']
    else:
        raise ValueError(s)
    r[7] = ('TruSeq stranded total RNA (Ribo-Zero Gold); line=409B2 HAND1-mCherry/HAND2-EGFP/MYH6-iRFP670' + (('; ' + r[7]) if r[7] else ''))
    rows.append(r)
finish('Okubo2021', rows)

# ---------------- Palpant2017 ----------------
rows = []
for s in expr_cols('Palpant2017'):
    base = s.split('_rep')[0]
    if base == 'CPC':
        r = [s, 'Day 5 cardiac progenitor cells (CPC)', '5', 'cardiogenic mesoderm (high Activin A) + WNT inhibition', '', 'CV', 'match', 'Bulk monolayer culture, unsorted.']
    elif base == 'C-EC':
        r = [s, 'Day 5 cardiogenic-mesoderm-derived endothelial cells (C-EC)', '5', 'cardiogenic mesoderm + VEGF/BMP4/bFGF/ascorbic acid', '', 'none', 'other', 'Endothelial (endocardial-like) lineage.']
    else:
        r = [s, 'Day 5 hemogenic-mesoderm-derived endothelial cells (H-EC)', '5', 'hemogenic mesoderm (high BMP4) + VEGF/BMP4/bFGF/ascorbic acid', '', 'none', 'other', 'Hemogenic endothelium (KDR+/CD34+).']
    orig = {'CPC': 'CPC RNA-seq', 'C-EC': 'C-EC RNAseq', 'H-EC': 'H-EC RNAseq'}[base] + ' rep' + s[-1]
    r[7] = f'TruSeq poly-A; line=RUES2 hESC; source column="{orig}"; ' + r[7]
    rows.append(r)
finish('Palpant2017', rows)
