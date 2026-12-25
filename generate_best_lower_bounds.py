#!/usr/bin/env python3
"""Generate a snapshot of the tightest certified lower floor per official QMBL instance.

Compare exact QMBL storage TOTAL fractions, not displayed rounded decimals, and
refuse inconsistent normalization among rows for the same instance. All source
rows remain in CERTIFIED_LOWER_BOUNDS.md; the CSV is a derived index only.
Explicit WITHDRAWN and CONDITIONAL rows are retained in histories but excluded from unconditional best selection.
"""
import argparse,csv,hashlib,re
from fractions import Fraction
from pathlib import Path
ROW=re.compile(r'^\|\s*`?[^ |`]+/[^ |`]+`?\s*\|')
NUMBER=re.compile(r'^(-?\d+(?:/\d+|\.\d+)?)')
HEADING=re.compile(r'^#{1,6} (.*)')

def exact(text):
    m=NUMBER.match(text.strip().replace('−','-'))
    if not m:raise ValueError(f'Cannot parse exact value: {text!r}')
    return Fraction(m.group(1))

def select(text):
    counts={};ratios={};best={};section='';row_count=0
    for line_no,line in enumerate(text.splitlines(),1):
        h=HEADING.match(line)
        if h:section=h.group(1)
        if not ROW.match(line):continue
        fields=[x.strip() for x in line.split('|')[1:-1]]
        if len(fields)!=5:raise ValueError(f'Unexpected table format on line {line_no}')
        ident=fields[0].replace('`','');phys,total=map(exact,fields[1:3]);row_count+=1
        if phys==0 and total!=0:raise ValueError(f'Inconsistent zero normalization for {ident}')
        if phys:
            ratio=total/phys
            if ratio<=0:raise ValueError(f'Nonpositive normalization for {ident}')
            if ident in ratios and ratios[ident]!=ratio:raise ValueError(f'Mismatched physical/total units for {ident}')
            ratios[ident]=ratio
        counts[ident]=counts.get(ident,0)+1
        # Construction ledger contains validated historical rows, including superseded.
        # A later equal-strength row is preferred, retaining its status and attribution.
        # A proof with a demonstrated certification defect is history only.
        if fields[4].upper().startswith(("WITHDRAWN:", "CONDITIONAL:")): continue
        if ident not in best or total>=best[ident]['total']:
            best[ident]=dict(physical=phys,total=total,method=fields[3],status=fields[4],section=section,line=line_no,physical_source=fields[1],total_source=fields[2])
    m=re.search(r'\*\*(\d+) distinct finite QMBL',text)
    if not m or len(counts)!=int(m.group(1)):raise ValueError(f'Unique-count mismatch {len(counts)} vs {m.group(1) if m else None}')
    if set(counts)-set(best): print('No active certificate (withdrawn/conditional history only):', ', '.join(sorted(set(counts)-set(best))))
    return best,counts,ratios,row_count

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--registry',default='CERTIFIED_LOWER_BOUNDS.md');ap.add_argument('--output',default='BEST_CERTIFIED_LOWER_BOUNDS.csv');ap.add_argument('--registry-ref',default='research-index');a=ap.parse_args()
    raw=Path(a.registry).read_bytes();text=raw.decode('utf-8');blob=hashlib.sha1(f'blob {len(raw)}\0'.encode()+raw).hexdigest();best,counts,ratios,n=select(text)
    fields=['instance','physical_lower_exact','storage_total_lower_exact','physical_lower_decimal','storage_total_lower_decimal','storage_per_physical_factor','proof_key','status_attribution','source_section','registry_line','historical_row_count','registry_blob_sha','source_url']
    with Path(a.output).open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields,lineterminator='\n');w.writeheader()
        for ident,x in sorted(best.items()):
            w.writerow(dict(instance=ident,physical_lower_exact=str(x['physical']),storage_total_lower_exact=str(x['total']),physical_lower_decimal=format(float(x['physical']),'.16g'),storage_total_lower_decimal=format(float(x['total']),'.16g'),storage_per_physical_factor=str(ratios.get(ident,'')),proof_key=x['method'],status_attribution=x['status'],source_section=x['section'],registry_line=x['line'],historical_row_count=counts[ident],registry_blob_sha=blob,source_url=f'https://github.com/jjoshua2/open-problems/blob/{a.registry_ref}/CERTIFIED_LOWER_BOUNDS.md#L{x["line"]}'))
    print(f'{len(best)} active unique instances, {len(counts)} historical unique instances; {n} ledger rows; all repeated normalization checks passed; source blob {blob}')
if __name__=='__main__':main()
