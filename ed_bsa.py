#!/usr/bin/env python3
"""Two-bulk SNP ED scan. Python 3.9+, standard library only."""
import argparse
from array import array
from bisect import bisect_left, bisect_right
from collections import Counter, deque
import csv
import gzip
from itertools import groupby
import json
import math
from pathlib import Path
import re
import sys
from typing import NamedTuple
from xml.sax.saxutils import escape

VERSION = "1.0.0"
SCORE_NAMES = {1: "ED", 2: "ED2", 4: "ED4", 5: "ED5"}
PLOT_LABELS = {1: "ED", 2: "ED²", 4: "ED⁴", 5: "ED⁵"}
LEVELS = {"P95": .95, "P99": .99, "P99.5": .995}
OK = (".", "PASS")


def open_text(path):
    with path.open("rb") as f:
        compressed = f.read(2) == b"\x1f\x8b"
    return (gzip.open if compressed else open)(path, "rt", encoding="utf-8-sig")


def header(f):
    lengths = {}
    for line in f:
        if line.startswith("##contig=<"):
            fields = dict(re.findall(r'(?:<|,)\s*(ID|length)=([^,>]+)', line))
            if "ID" in fields and fields.get("length", "").isdigit():
                lengths[fields["ID"]] = int(fields["length"])
        if line.startswith("#CHROM\t"):
            names = line.rstrip("\r\n").split("\t")[9:]
            if not names or len(set(names)) != len(names):
                raise ValueError("VCF needs unique sample names.")
            return names, lengths
    raise ValueError("No tab-delimited #CHROM header. Supply a VCF, not BCF or a table.")


def records(f, n, selected, qc):
    for line in f:
        if not line.strip():
            continue
        d = line.rstrip("\r\n").split("\t")
        if len(d) != n + 9:
            raise ValueError("Wrong VCF column count near " + line[:50])
        if selected and d[0] not in selected:
            qc["outside_chrom_selection"] += 1
            continue
        yield d


def number(v, name, missing):
    if v in (None, "."):
        missing[name] += 1
        return None
    x = float(v)
    if not math.isfinite(x):
        raise ValueError("Non-finite " + name)
    return x


def raw_quality(d, missing):
    info = dict(t.split("=", 1) for t in d[7].split(";") if "=" in t)
    qual = number(d[5], "QUAL", missing)
    qd, rank, fs, dp, mq = (number(info.get(k), k, missing)
                             for k in ("QD", "ReadPosRankSum", "FS", "DP", "MQ"))
    first = ((qd is not None and qd < 2) or (rank is not None and rank < -8)
             or (fs is not None and fs > 60) or (qual is not None and qual < 30)
             or (dp is not None and dp < 4))
    second = (qd is not None and qd < 4) or (mq is not None and mq < 40)
    return first, second


def initial_filter(rows, opt, qc, missing, state):
    prev, seen = 0, set()
    for d in rows:
        pos = int(d[1])
        if pos < 1 or pos < prev:
            raise ValueError(f"Invalid or unsorted position {d[0]}:{pos}")
        if pos != prev:
            seen.clear()
        prev = state["last"] = pos
        key = (d[3], d[4])
        if key in seen:
            raise ValueError(f"Duplicate variant {d[0]}:{pos} {key}")
        seen.add(key)
        qc["input"] += 1
        if qc["input"] % 1000000 == 0:
            print(f"{qc['input']:,} records scanned", file=sys.stderr, flush=True)
        if d[6] not in OK:
            qc["site_filter"] += 1
            continue
        # Include multi-allelic SNPs for cluster detection before biallelic QC.
        if len(d[3]) != 1 or not re.fullmatch(r"[ACGTN*](?:,[ACGTN*])*", d[4]) or d[4] == "*":
            qc["not_snp"] += 1
            continue
        if opt.filtered:
            yield pos, d, False
        else:
            fail1, fail2 = raw_quality(d, missing)
            if fail1:
                qc["hard_filter_1"] += 1
                continue
            yield pos, d, fail2


def clusters(rows, filtered, qc):
    # Only the last two records can join a future triple spanning <= 4 bases.
    if filtered:
        for pos, d, _ in rows:
            yield pos, d
        return
    queue = deque()

    def emit():
        p, d, fail2, clustered = queue.popleft()
        if clustered:
            qc["cluster"] += 1
        elif fail2:
            qc["hard_filter_2"] += 1
        else:
            yield p, d

    for pos, d, fail2 in rows:
        queue.append([pos, d, fail2, False])
        if len(queue) == 3:
            if pos - queue[0][0] < 4:
                for item in queue:
                    item[3] = True
            yield from emit()
    while queue:
        yield from emit()


def sample_counts(d, indices, opt, qc, missing):
    fmt = d[8].split(":")
    pools = [dict(zip(fmt, d[i].split(":"))) for i in indices]
    if any(pool.get("FT", ".") not in OK for pool in pools):
        qc["sample_filter"] += 1
        return
    if not opt.filtered:
        gq = [number(pool.get("GQ"), "GQ", missing) for pool in pools]
        if any(x is not None and x < 5 for x in gq):
            qc["low_gq"] += 1
            return
    if d[3] not in ("A","C","G","T") or d[4] not in ("A","C","G","T") or d[3] == d[4]:
        qc["not_biallelic_acgt"] += 1
        return
    if any(not re.fullmatch(r"[01](?:[/|][01])*", pool.get("GT","")) for pool in pools):
        qc["bad_gt"] += 1
        return
    ad = [pool.get("AD","") for pool in pools]
    if any(not re.fullmatch(r"[0-9]+,[0-9]+", a) for a in ad):
        qc["bad_ad"] += 1
        return
    (r0, a0), (r1, a1) = (map(int, a.split(",")) for a in ad)
    n0, n1 = r0+a0, r1+a1
    if min(r0+r1, a0+a1) < opt.min_mac:
        qc["low_mac"] += 1
    elif min(n0,n1) == 0:
        qc["zero_depth"] += 1
    elif max(float(format(a0/n0, ".2f")), float(format(a1/n1, ".2f"))) < opt.min_alt:
        qc["low_alt_index"] += 1
    elif min(n0,n1) < opt.min_depth:
        qc["low_depth"] += 1
    else:
        qc["kept"] += 1
        return r0, a0, r1, a1, a0/n0, a1/n1


class Window(NamedTuple):
    chrom: str
    start: int
    end: int
    center: int
    markers: int
    max_gap: int
    eligible: int
    delta_mean: float
    abs_mean: float
    score_mean: float


def scan(chrom, length, positions, delta, scores, opt):
    gaps = array("q", (b-a for a,b in zip(positions, positions[1:])))
    for start in range(1, length-opt.window+2, opt.step):
        end = start+opt.window-1
        i, j = bisect_left(positions, start), bisect_right(positions, end)
        n = j-i
        gap = max(positions[i]-start, end-positions[j-1], max(gaps[i:j-1],default=0)) if n else opt.window
        valid = n >= opt.min_snps and gap <= opt.max_gap
        means = (None, None, None)
        if valid:
            values = delta[i:j]
            means = math.fsum(values)/n, math.fsum(map(abs, values))/n, math.fsum(scores[i:j])/n
        yield Window(chrom, start, end, (start+end)//2, n, gap, int(valid), *means)


def chromosome(rows, chrom, indices, opt, qc, missing, length, sites):
    state = {}
    initial = initial_filter(rows, opt, qc, missing, state)
    pos, delta, scores = array("q"), array("d"), array("d")
    for p, d in clusters(initial, opt.filtered, qc):
        counts = sample_counts(d, indices, opt, qc, missing)
        if counts is None:
            continue
        f0, f1 = counts[-2:]
        diff = f1-f0
        ed = math.sqrt(2)*abs(diff)
        score = 4*diff**4 if opt.power == 4 else ed**opt.power
        pos.append(p)
        delta.append(diff)
        scores.append(score)
        if sites:
            site = (chrom, p, d[3], d[4], *counts, diff, abs(diff), ed)
            sites.writerow(site if opt.power == 1 else site + (score,))
    if length is None:
        length = state["last"]
        source = "last_POS"
    else:
        source = "contig_or_fai"
    if length < state["last"]:
        raise ValueError(f"Position outside reference on {chrom}")
    wins = list(scan(chrom, length, pos, delta, scores, opt))
    return wins, dict(chrom=chrom, length=length, length_source=source, SNPs=len(pos),
                      windows=len(wins), eligible=sum(w.eligible for w in wins))


def quantile(sorted_values, q):
    k = (len(sorted_values)-1)*q
    i = int(k)
    return sorted_values[i] + (k-i)*(sorted_values[math.ceil(k)]-sorted_values[i])


def intervals(windows, cutoff, step):
    blocks = []
    run = []
    for w in windows:
        if not w.eligible or w.score_mean <= cutoff:
            continue
        if run and (w.chrom != run[-1].chrom or w.start-run[-1].start != step):
            blocks.append(run)
            run = []
        run.append(w)
    if run:
        blocks.append(run)
    return sorted(blocks, key=lambda block: max(w.score_mean for w in block), reverse=True)


def table(path, names, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(names)
        for row in rows:
            writer.writerow(["NA" if x is None else x for x in row])


def summarize(windows, opt):
    name = SCORE_NAMES[opt.power]
    values = sorted(w.score_mean for w in windows if w.eligible)
    limits = {k:quantile(values,q) for k,q in LEVELS.items()} if values else {}
    peaks, summary = [], []
    for level, limit in limits.items():
        blocks = intervals(windows, limit, opt.step)
        summary.append((level, limit, len(windows), len(values), sum(map(len,blocks)),len(blocks)))
        for rank, block in enumerate(blocks, 1):
            peak = max(block, key=lambda w:w.score_mean)
            a,b = block[0].start, block[-1].end
            peaks.append((level, rank, peak.chrom, a, b, b-a+1, len(block), peak.center,
                          peak.score_mean, peak.start, peak.end, peak.markers, limit))
    table(opt.out/"thresholds.tsv", "level cutoff windows eligible above intervals".split(), summary)
    table(opt.out/"intervals.tsv",
          f"level rank chrom start end length windows peak_center peak_{name} peak_start peak_end peak_markers cutoff".split(), peaks)
    table(opt.out/"windows.tsv", [*Window._fields[:-1], name+"_mean", *("above_"+k for k in LEVELS)],
          ((*w, *(int(w.score_mean > limits[k]) if w.eligible else None for k in LEVELS)) for w in windows))
    return limits


def plot(path, windows, meta, limits, step, power):
    """Vector plot with independent segments across gaps and chromosomes."""
    total = sum(m["length"] for m in meta)
    top = max(max(w.score_mean for w in windows if w.eligible)*1.08, 1e-10)
    def y(v):
        return 420-340*v/top
    lines = ['<svg xmlns="http://www.w3.org/2000/svg" width="1300" height="500" viewBox="0 0 1300 500">',
             '<rect width="100%" height="100%" fill="white"/>',
             '<g font-family="Arial,sans-serif" font-size="14" fill="#183145">',
             f'<text x="85" y="42" font-size="23" font-weight="bold">Window mean {PLOT_LABELS[power]}</text>']
    for i in range(6):
        z = top*i/5
        lines.append(f'<path stroke="#dee5eb" d="M85 {y(z)}H1270"/>')
        lines.append(f'<text x="75" y="{y(z)+5}" text-anchor="end">{z:.3g}</text>')
    offset = 85
    data = {k:list(group) for k,group in groupby(windows, key=lambda w:w.chrom)}
    for i, m in enumerate(meta):
        width = m["length"]*1185/total
        c = escape(m["chrom"])
        color = ("#115a83","#209984")[i%2]
        lines.append(f'<path d="M{offset} 80V420" stroke="#d9e1e6"/>')
        if width > 7*len(c):
            lines.append(f'<text text-anchor="middle" x="{offset+width/2}" y="446">{c}</text>')
        segments = []
        prev = None
        for w in data.get(m["chrom"],[]):
            if not w.eligible:
                prev = None
                continue
            x = offset+w.center/m["length"]*width
            v = y(w.score_mean)
            cmd = "M" if prev is None or w.start-prev != step else "L"
            segments.append(f"{cmd}{x:.3f},{v:.3f}")
            if cmd == "M":
                lines.append(f'<circle cx="{x}" cy="{v}" r="1.2" fill="{color}"/>')
            prev = w.start
        lines.append(f'<path stroke="{color}" stroke-width="1.3" fill="none" d="{" ".join(segments)}"><title>{c}</title></path>')
        offset += width
    for i,(k,col) in enumerate([("P95","#c37916"),("P99","#b8354b")]):
        x = 814+218*i
        lines.append(f'<path stroke="{col}" stroke-width="1.5" stroke-dasharray="6 4" d="M85 {y(limits[k])}H1270 M{x} 36h34"/>')
        lines.append(f'<text x="{x+42}" y="41" fill="{col}">{k}  {limits[k]:.5g}</text>')
    lines.append('<text x="675" y="480" text-anchor="middle">Chromosome (physical position)</text></g></svg>')
    path.write_text("\n".join(lines),encoding="utf-8")


def run(opt):
    with open_text(opt.vcf) as f:
        samples, lengths = header(f)
        if opt.list_samples:
            print(*samples, sep="\n")
            return 0
        if opt.b0 is None and opt.b1 is None and len(samples)==2:
            opt.b0, opt.b1 = samples
        if opt.b0 not in samples or opt.b1 not in samples or opt.b0 == opt.b1:
            raise ValueError("Specify two different samples using --b0 and --b1. Available: "+", ".join(samples))
        indices = [9+samples.index(name) for name in (opt.b0,opt.b1)]
        if opt.fai:
            with open_text(opt.fai) as fai:
                for line in fai:
                    if not line.strip():
                        continue
                    if len(line.split()) < 2:
                        raise ValueError("Expected chromosome and length in --fai")
                    c,n = line.split()[:2]
                    if c in lengths and lengths[c]!=int(n):
                        raise ValueError("Reference length conflict: "+c)
                    lengths[c] = int(n)
        selected = set(opt.chrom.split(",")) if opt.chrom else set()
        opt.out.mkdir(parents=True,exist_ok=False)
        print(f"{SCORE_NAMES[opt.power]}  B0={opt.b0}  B1={opt.b1}  output={opt.out}",flush=True)
        qc, missing = Counter(), Counter()
        windows, meta, seen = [], [], set()
        stream = records(f, len(samples), selected, qc)
        handle = None
        sites = None
        if not opt.no_sites:
            handle = gzip.open(opt.out/"sites.tsv.gz","wt",encoding="utf-8",newline="",compresslevel=2)
            sites = csv.writer(handle,delimiter="\t",lineterminator="\n")
            columns = "chrom pos ref alt B0_ref B0_alt B1_ref B1_alt B0_AF B1_AF delta abs_delta ED".split()
            if opt.power != 1:
                columns.append(SCORE_NAMES[opt.power])
            sites.writerow(columns)
        try:
            for c, rows in groupby(stream, key=lambda d:d[0]):
                if c in seen:
                    raise ValueError("Non-contiguous chromosome: "+c)
                seen.add(c)
                wins, m = chromosome(rows,c,indices,opt,qc,missing,lengths.get(c),sites)
                windows.extend(wins)
                meta.append(m)
                print(f"{c}  {m['SNPs']:,} SNPs  {m['eligible']}/{m['windows']} eligible windows",flush=True)
        finally:
            if handle:
                handle.close()
    if selected-seen:
        raise ValueError("No records for requested chromosome(s): "+",".join(sorted(selected-seen)))
    if not seen:
        raise ValueError("No VCF records.")
    assert qc["input"] == sum(n for k,n in qc.items() if k not in ("input","outside_chrom_selection"))
    warnings = []
    if any(m["length_source"]=="last_POS" for m in meta):
        warnings.append("Missing contig length. Used last input POS on affected chromosomes. Supply --fai for exact ends.")
    if missing:
        warnings.append("Some quality annotations are absent. Only observed values were tested. See missing_annotations.")
    if not qc["kept"]:
        warnings.append("No SNPs retained. Check FORMAT/GT, FORMAT/AD and QC counts.")
    limits = summarize(windows,opt)
    if limits:
        plot(opt.out/(SCORE_NAMES[opt.power]+".svg"),windows,meta,limits,opt.step,opt.power)
        print("  ".join(f"{name}={v:.8g}" for name,v in limits.items()))
    else:
        warnings.append("No eligible full window. No empirical thresholds, intervals or plot can be estimated.")
    for msg in warnings:
        print("WARNING:",msg,file=sys.stderr)
    table(opt.out/"chromosomes.tsv",list(meta[0]),(m.values() for m in meta))
    table(opt.out/"qc.tsv",["category","records"],qc.items())
    report = dict(version=VERSION, status="ok" if limits else "no_eligible_windows",
                  parameters=vars(opt), counts=qc, missing_annotations=missing,
                  thresholds=limits,warnings=warnings)
    (opt.out/"run.json").write_text(json.dumps(report,indent=2,default=str,ensure_ascii=False)+"\n",encoding="utf-8")
    return 0 if limits else 2


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("--version", action="version", version=f"BSA-ED {VERSION}")
    p.add_argument("--power", type=int, choices=tuple(SCORE_NAMES), default=4,
                   help="Raise each SNP's ED to this power before averaging")
    p.add_argument("vcf",type=Path,help="Coordinate-sorted joint .vcf or .vcf.gz")
    p.add_argument("--list-samples",action="store_true",help="Print VCF samples and exit")
    p.add_argument("--b0",help="First bulk (low); two-sample default: first VCF column")
    p.add_argument("--b1",help="Second bulk (high); two-sample default: second VCF column")
    p.add_argument("-o","--out",type=Path,default=Path("ED_result"),help="New output directory")
    p.add_argument("--chrom",help="Comma-separated chromosome names; default: all with records")
    p.add_argument("--fai",type=Path,help="Reference .fai or two-column chromosome lengths")
    p.add_argument("--filtered",action="store_true",help="Already hard-filtered VCF: skip INFO/QUAL, GQ and SNP cluster re-filtering")
    p.add_argument("--min-depth",type=int,default=10,help="Minimum REF+ALT per bulk")
    p.add_argument("--min-mac",type=int,default=3,help="Minimum combined minor read count")
    p.add_argument("--min-alt",type=float,default=.30,help="Minimum rounded ALT fraction in either bulk")
    p.add_argument("--window",type=int,default=1000000,help="Window size (bp)")
    p.add_argument("--step",type=int,default=50000,help="Window step (bp)")
    p.add_argument("--min-snps",type=int,default=20,help="Minimum SNPs per window")
    p.add_argument("--max-gap",type=int,help="Maximum gap (bp); default: half window")
    p.add_argument("--no-sites",action="store_true",help="Omit the large per-SNP output")
    opt = p.parse_args()
    if opt.max_gap is None:
        opt.max_gap = opt.window//2
    if not (1 <= opt.step <= opt.window and 0 <= opt.max_gap <= opt.window and
            opt.min_snps>=1 and opt.min_depth>=1 and opt.min_mac>=0 and 0<=opt.min_alt<=1):
        p.error("Invalid QC or window parameters. Require 1 <= step <= window.")
    try:
        return run(opt)
    except FileExistsError:
        p.exit(1, f"Output already exists. Choose a new -o directory: {opt.out}\n")
    except (ValueError, OSError, EOFError) as exc:
        p.exit(1, f"ERROR: {exc}\n")


if __name__ == "__main__":
    sys.exit(main())
