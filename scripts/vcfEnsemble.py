import argparse
import heapq
import re
import pysam
from itertools import groupby
from cyvcf2 import VCF
from pathlib import Path

_HDR_RE = re.compile(r'^##(INFO|FORMAT|FILTER)=<ID=([^,>]+)')

def _merge_headers(template, paths):
    seen = set()
    for line in template.raw_header.splitlines():
        m = _HDR_RE.match(line)
        if m:
            seen.add((m.group(1), m.group(2)))
    for path in paths[1:]:
        for line in VCF(path).raw_header.splitlines():
            m = _HDR_RE.match(line)
            if not m:
                continue
            key = (m.group(1), m.group(2))
            if key in seen:
                continue
            try:
                template.add_to_header(line)
            except Exception as e:
                raise RuntimeError(f"Could not add header line from {path}: {line}") from e
            seen.add(key)

def _stream(path, idx, rank):
    for rec in VCF(path):
        yield rank[rec.CHROM], rec.POS, idx, rec

def _finalize(rec, callers_tag):
    """Return the VCF line with FILTER cleared and CALLERS appended to INFO."""
    f = str(rec).rstrip("\n").split("\t", 8)   # keep sample columns in f[8]
    f[6] = "PASS"
    if callers_tag:
        tag = f"CALLERS={callers_tag}"
        if f[7] == ".":
            f[7] = tag
        else:
            fields = f[7].split(";")
            fields.append(tag)
            f[7] = ";".join(sorted(fields, key=lambda x: x.split("=", 1)[0]))

    return "\t".join(f) + "\n"

def ensemble(vcf_paths, out_path, numpass=2, names=None, nofiltered=False):
    template = VCF(vcf_paths[0])
    rank = {c: i for i, c in enumerate(template.seqnames)}
    _merge_headers(template, vcf_paths)
    if names:
        template.add_to_header('##INFO=<ID=CALLERS,Number=.,Type=String,'
                               'Description="Individual caller support">')
    header = template.raw_header                # ends with the #CHROM line

    gz = out_path.endswith(".gz")
    out = pysam.BGZFile(out_path, "wb") if gz else open(out_path, "wb")
    out.write(header.encode())

    streams = [_stream(p, i, rank) for i, p in enumerate(vcf_paths)]
    merged = heapq.merge(*streams, key=lambda t: (t[0], t[1], t[2]))

    for _, group in groupby(merged, key=lambda t: (t[0], t[1])):
        calls = {}
        for _, _, idx, rec in group:
            if nofiltered and rec.FILTER not in (None, "PASS"):
                continue
            key = (rec.REF.upper(), tuple(a.upper() for a in rec.ALT))
            entry = calls.setdefault(key, [rec, []])
            if not entry[1] or entry[1][-1] != idx:
                entry[1].append(idx)

        for rec, callers in calls.values():
            if len(callers) >= numpass:
                tag = ",".join(names[i] for i in callers) if names else None
                out.write(_finalize(rec, tag).encode())
    out.close()
    if gz:
        pysam.tabix_index(out_path, preset="vcf", force=True)

def main():
    parser = argparse.ArgumentParser(description='output file')
    parser.add_argument("path", nargs="+", type=Path, help='input vcf file paths')
    parser.add_argument('-o', '--output', help='output vcf file path', required=True)
    parser.add_argument('-m', '--names', help='comma-separated names of callers', required=True)
    parser.add_argument('-n', '--numpass', type=int, help='minimum number of callers to keep the variant', required=False)
    parser.add_argument('-f', '--nofiltered', action='store_true', help='output only PASS calls', required=False)

    args = parser.parse_args()
    vcf_paths = []
    for input_file in args.path:
        vcf_paths.append(str(input_file))
    names = re.split(pattern=",", string=args.names)
    out_path = args.output
    numpass = args.numpass
    nofiltered = args.nofiltered

    ensemble(vcf_paths=vcf_paths,
             names=names,
             out_path=out_path,
             numpass=numpass,
             nofiltered=nofiltered)


if __name__ == '__main__':
    main()
