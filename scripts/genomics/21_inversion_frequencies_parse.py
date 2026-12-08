#!/usr/bin/env python3
"""Parse samtools mpileup output at Kapun (2014) inversion markers into
per-replicate x per-inversion frequency tables.

Inversion frequency at a marker = (reads matching the inversion-specific allele)
/ (total A/C/G/T reads). Per inversion per sample we report the mean and median
across markers, plus mean coverage. The mpileup was produced WITHOUT -f, so the
read-base column shows literal bases (no . / ,); we strip start (^q), end ($),
indels (+/-N...), and skips (*<>) before counting.

Usage: 21_inversion_frequencies_parse.py <markers.map> <pileup_dir> <out_dir>
  markers.map : "chrom:pos\\tinversion\\tallele" per line
  pileup_dir  : contains pileup_<sample>.txt files (sample like EBO_rep01_gen20)
"""
import sys, re, glob, os, statistics

mapf, scr, out_dir = sys.argv[1], sys.argv[2], sys.argv[3]

inv_allele, inv_name = {}, {}
for ln in open(mapf):
    k, inv, al = ln.rstrip("\n").split("\t")
    inv_allele[k] = al.upper(); inv_name[k] = inv

_indel = re.compile(r'[+-](\d+)')
def base_calls(s):
    out = []; i = 0; n = len(s)
    while i < n:
        c = s[i]
        if c == '^': i += 2; continue          # read start + mapping-quality char
        if c == '$': i += 1; continue           # read end
        if c in '+-':                            # indel: +N or -N followed by N bases
            m = _indel.match(s, i); i = m.end() + int(m.group(1)); continue
        if c in '*<>': i += 1; continue          # deletion placeholder / ref skip
        if c in 'ACGTNacgtn': out.append(c.upper())
        i += 1
    return out

# EBO_rep01..05 -> O_rep01..05 ; EB_rep01..05 -> O_rep06..10 (regimes naming)
def regime_rep(sample):
    m = re.match(r'(EBO|EB|CBO|CB)_rep(\d+)_gen(\d+)', sample)
    grp, rep, gen = m.group(1), int(m.group(2)), m.group(3)
    if grp in ('EBO', 'EB'):
        reg = 'O'; rep_out = rep if grp == 'EBO' else rep + 5
    else:
        reg = 'B'; rep_out = rep if grp == 'CBO' else rep + 5
    return reg, f"{rep_out:02d}", gen

rows_long, per_marker = [], []
for pf in sorted(glob.glob(os.path.join(scr, "pileup_*.txt"))):
    sample = os.path.basename(pf)[len("pileup_"):-4]
    reg, rep, gen = regime_rep(sample)
    per_inv = {}
    for ln in open(pf):
        f = ln.rstrip("\n").split("\t")
        if len(f) < 5: continue
        key = f"{f[0]}:{f[1]}"
        if key not in inv_allele: continue
        acgt = [b for b in base_calls(f[4]) if b in 'ACGT']; tot = len(acgt)
        al = inv_allele[key]; cnt = sum(1 for b in acgt if b == al)
        fr = cnt / tot if tot else float('nan')
        per_inv.setdefault(inv_name[key], []).append((fr, tot))
        per_marker.append((sample, reg, rep, gen, inv_name[key], f[0], int(f[1]),
                           al, cnt, tot, f"{fr:.4f}"))
    for inv in sorted(per_inv):
        frs = [x for x, _ in per_inv[inv] if x == x]
        covs = [t for _, t in per_inv[inv]]
        rows_long.append((reg, rep, gen, inv, len(frs), round(statistics.mean(covs)),
                          round(statistics.mean(frs), 4), round(statistics.median(frs), 4)))

os.makedirs(out_dir, exist_ok=True)
with open(os.path.join(out_dir, "inversion_frequencies.csv"), "w") as o:
    o.write("regime,replicate,generation,inversion,n_markers,mean_cov,mean_freq,median_freq\n")
    for r in sorted(rows_long): o.write(",".join(map(str, r)) + "\n")
with open(os.path.join(out_dir, "inversion_marker_detail.csv"), "w") as o:
    o.write("sample,regime,replicate,generation,inversion,chrom,pos,inv_allele,inv_count,total,freq\n")
    for r in per_marker: o.write(",".join(map(str, r)) + "\n")
