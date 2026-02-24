#!/usr/bin/env python3
import argparse
import csv
import gzip
import subprocess
from pathlib import Path


def open_maybe_gzip(path):
    if str(path).endswith('.gz'):
        return gzip.open(path, 'rt')
    return open(path, 'r')


def load_mitomap(path):
    db = {}
    with open_maybe_gzip(path) as fh:
        reader = csv.DictReader(fh, delimiter='\t')
        required = {'CHROM', 'POS', 'REF', 'ALT'}
        if not required.issubset(reader.fieldnames or []):
            missing = required - set(reader.fieldnames or [])
            raise ValueError(f'MITOMAP file missing required columns: {sorted(missing)}')
        for row in reader:
            key = (row['CHROM'], row['POS'], row['REF'], row['ALT'])
            db[key] = {
                'MITOMAP_STATUS': row.get('MITOMAP_STATUS', ''),
                'MITOMAP_DISEASE': row.get('MITOMAP_DISEASE', ''),
                'MITOMAP_HET_LEVEL': row.get('MITOMAP_HET_LEVEL', ''),
            }
    return db


def parse_info(info):
    d = {}
    if info == '.':
        return d
    for token in info.split(';'):
        if '=' in token:
            k, v = token.split('=', 1)
            d[k] = v
        else:
            d[token] = True
    return d


def format_info(d):
    if not d:
        return '.'
    parts = []
    for k, v in d.items():
        if v is True:
            parts.append(k)
        else:
            parts.append(f'{k}={v}')
    return ';'.join(parts)


def main():
    parser = argparse.ArgumentParser(description='Annotate VCF with MITOMAP TSV database')
    parser.add_argument('--input-vcf', required=True)
    parser.add_argument('--mitomap', required=True)
    parser.add_argument('--output-vcf', required=True)
    args = parser.parse_args()

    mitomap = load_mitomap(args.mitomap)

    out_plain = str(Path(args.output_vcf).with_suffix(''))

    with gzip.open(args.input_vcf, 'rt') as fin, open(out_plain, 'w') as fout:
        header_done = False
        for line in fin:
            if line.startswith('##'):
                fout.write(line)
                continue
            if line.startswith('#CHROM') and not header_done:
                fout.write('##INFO=<ID=MITOMAP_STATUS,Number=1,Type=String,Description="MITOMAP status">\n')
                fout.write('##INFO=<ID=MITOMAP_DISEASE,Number=1,Type=String,Description="MITOMAP disease annotation">\n')
                fout.write('##INFO=<ID=MITOMAP_HET_LEVEL,Number=1,Type=String,Description="MITOMAP heteroplasmy level">\n')
                fout.write(line)
                header_done = True
                continue

            fields = line.rstrip('\n').split('\t')
            chrom, pos, _, ref, alt = fields[:5]
            info = parse_info(fields[7])

            key = (chrom, pos, ref, alt)
            ann = mitomap.get(key)
            if ann:
                for k, v in ann.items():
                    if v:
                        info[k] = v.replace(' ', '_')

            fields[7] = format_info(info)
            fout.write('\t'.join(fields) + '\n')

    subprocess.run(['bgzip', '-f', out_plain], check=True)
    subprocess.run(['tabix', '-f', '-p', 'vcf', args.output_vcf], check=True)


if __name__ == '__main__':
    main()
