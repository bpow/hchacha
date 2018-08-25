#!/usr/bin/env python

from __future__ import print_function

import sys
import argparse
import re
import collections
import gzip
import os.path


contig_pattern = re.compile(r'##contig=<ID=([^,]+),length=(\d+)>')

parser = argparse.ArgumentParser(description="Change chromosome names to/from accessions")
parser.add_argument('--assembly', '-a', action='store', help='GRCh assembly version', default='38', choices=('37', '38'))
parser.add_argument('--column', '-c', action='store', default='1', help='column (1-based) to look for the chromosome in, default = 1')
parser.add_argument('--delimiter', '-d', action='store', default='\t', help='column delimiter, default is <TAB>')
parser.add_argument('--format', '-f', action='store', help='format of file', choices=('vcf', 'fasta', 'tsv', 'csv', 'sam', 'chaintarget', 'chainquery'), default='tsv')
parser.add_argument('--silent', '-s', action='store_true', help='silently pass through identifiers that are not recognized (otherwise throw exception)')
parser.add_argument('--target', '-t', action='store', default='refseq', help='target naming system', choices=('ensembl', 'genbank', 'refseq', 'ucsc'))

args = parser.parse_args()

# Read the appropriate mappings of chromosome names
# data originally from location like:
# https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.38_GRCh38.p12/GCF_000001405.38_GRCh38.p12_assembly_report.txt
if args.assembly == '37':
    assembly_report = 'GCF_000001405.25_GRCh37.p13_assembly_report.txt.gz'
elif args.assembly == '38':
    assembly_report = 'GCF_000001405.38_GRCh38.p12_assembly_report.txt.gz'
else:
    raise RuntimeError("Assembly %s is not recognized"%args.assembly)

assembly_report = os.path.join(os.path.dirname(__file__), assembly_report)

# ensembl uses Sequence-Name for full chromosomes, otherwise Genbank-Accn
# GenBank and RefSeq use GenBank-Accn and Refseq-Accn (of course...)
# UCSC uses UCSC-style-name

translate = dict()
columns = 'Sequence-Name Sequence-Role Assigned-Molecule Assigned-Molecule-Location/Type GenBank-Accn Relationship RefSeq-Accn Assembly-Unit Sequence-Length UCSC-style-name'.split()
target_column = {
    'ensembl': 4,
    'genbank': 4,
    'refseq': 6,
    'ucsc': 9
}[args.target]
for row in (line.rstrip().split('\t') for line in gzip.open(assembly_report, 'rt') if not line.startswith('#')):
    # The GRCh38.p12 file seems to have a bug in it...
    if row[4] == 'KI270752.1':
        row[6] = 'NT_187507.1'
    translated = row[target_column]
    # handle chromosomes in ensembl-- use shortened name
    if args.target == 'ensembl' and (translated.startswith('CM') or translated.startswith('J')):
        translated = row[0]
    for alias in (row[i] for i in (0, 4, 6, 9)):
        translate[alias] = translated

column = int(args.column) - 1
delim = args.delimiter

def handle_key_error(key, line):
    if args.silent:
        print(line, end='')
    else:
        raise Exception('identifier "%s" not found for %s'%(key, args.target))

if args.format == 'sam':
    column = 2
elif args.format == 'chaintarget':
    column = 2
    delim = ' '
elif args.format == 'chainquery':
    column = 7
    delim = ' '

if args.format == 'fasta':
    for line in sys.stdin:
        if line.startswith('>'):
            old_identifier = line[1:].split()[0]
            try:
                translated_line = '>%s %s'%(translate[old_identifier], line[(len(old_identifier)+1):])
                print(translated_line, end='')
            except KeyError:
                handle_key_error(old_identifier, line)
        else:
            print(line, end='')

else: # everything else besides FASTA
    for line in sys.stdin:
        if args.format == 'vcf':
            # special handling for header lines-- most pass-through, but translate the 'contig' lines
            if line.startswith('#'):
                if line.startswith('##contig=<'):
                    m = contig_pattern.match(line)
                    if m:
                        g = m.groups()
                        try:
                            line = '##contig=<ID=%s,length=%s>\n'%(translate[g[0]], g[1])
                        except KeyError:
                            handle_key_error(g[0], line)
                            continue
                print(line, end='')
                continue

        if args.format == 'sam':
            if line.startswith('@SQ'):
                print('@SQ', end='')
                for f in line.rstrip('\n').split('\t'):
                    print('\t', end='')
                    if f.startswith('SN:'):
                        try:
                            seq = translate[f[3:]]
                        except KeyError:
                            handle_key_error(f[3:], line)
                        print('SN:', end='')
                        print(seq, end='')
                    else:
                        print(f, end='')
                print()
                continue
            elif line.startswith('@'):
                print(line, end='')
                continue

        if args.format.startswith('chain') and not line.startswith('chain'):
            print(line, end='')
            continue

        row = line.rstrip('\n').split(delim)
        try:
            row[column] = translate[row[column]]
            # handle the contig for the paired sequence in sam
            if 'sam' == args.format and row[6] != '=':
                row[6] = translate[row[6]]
        except IndexError:
            print(line, end='')
            continue
        except KeyError:
            if 'sam' == args.format:
                handle_key_error('%s or %s'%(row[column], row[6]), line)
            else:
                handle_key_error(row[column], line)
            continue
        print(delim.join(row))


