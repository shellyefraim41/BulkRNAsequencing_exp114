import sys, gzip, csv
sys.stdout.reconfigure(errors='replace')
path, out = sys.argv[1], sys.argv[2]
keep = ['!Sample_title','!Sample_geo_accession','!Sample_source_name_ch1','!Sample_characteristics_ch1','!Sample_treatment_protocol_ch1','!Sample_description','!Sample_supplementary_file_1']
rows = {}
order = []
with gzip.open(path,'rt',encoding='utf-8',errors='replace') as f:
    for line in f:
        if not line.startswith('!Sample_'): continue
        parts = next(csv.reader([line.rstrip('\n')], delimiter='\t'))
        k = parts[0]
        if k not in keep: continue
        i = 1
        kk = k
        while kk in rows: i += 1; kk = f"{k}_{i}"
        rows[kk] = parts[1:]; order.append(kk)
n = len(rows['!Sample_geo_accession'])
with open(out,'w',encoding='utf-8',newline='') as o:
    w = csv.writer(o, delimiter='\t')
    w.writerow([k.replace('!Sample_','') for k in order])
    for j in range(n):
        w.writerow([rows[k][j] if j < len(rows[k]) else '' for k in order])
print(n, order)
