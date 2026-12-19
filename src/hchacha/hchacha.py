#!/usr/bin/env python

import sys
import argparse
import re
import gzip
import os

contig_pattern = re.compile(r"##contig=<ID=([^,>]+)(.*)")
# VCF breakend mate positions in ALT: ]chr:pos] or [chr:pos[. Greedy name match
# splits at the last colon (HLA contigs contain colons); <ctg> names are
# assembly contigs, not reference sequences, so they are excluded.
breakend_pattern = re.compile(r"([\[\]])([^\[\]<>,]+):(\d+)\1")


class UnknownIdentifierError(LookupError):
    pass


def make_translation(assembly="38", target="refseq", silent=False):
    # Read the appropriate mappings of chromosome names
    # data originally from location like:
    # https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.38_GRCh38.p12/GCF_000001405.38_GRCh38.p12_assembly_report.txt
    
    assembly_report = os.path.join(os.path.dirname(__file__),
                                   "data/GRCh%s.tsv.gz" % assembly)

    if not os.path.exists(assembly_report):
        raise RuntimeError("Assembly %s is not recognized" % assembly)

    # ensembl uses Sequence-Name for full chromosomes, otherwise Genbank-Accn
    # GenBank and RefSeq use GenBank-Accn and Refseq-Accn (of course...)
    # UCSC uses UCSC-style-name

    # Columns: 0 Sequence-Name, 1 Sequence-Role, 2 Assigned-Molecule,
    # 3 Assigned-Molecule-Location/Type, 4 GenBank-Accn, 5 Relationship,
    # 6 RefSeq-Accn, 7 Assembly-Unit, 8 Sequence-Length, 9 UCSC-style-name
    mapping = dict()
    target_column = {"ensembl": 4, "genbank": 4, "refseq": 6, "ucsc": 9}[target]

    with gzip.open(assembly_report, "rt") as inf:
        for line in inf:
            if line.startswith("#"):
                continue
            row = line.rstrip().split("\t")
            translated = row[target_column]
            # NCBI uses "na" for missing names; a sequence may also appear in
            # another row (from a different patch release) where it is named
            if translated == "na":
                continue
            # handle chromosomes in ensembl-- use shortened name
            if target == "ensembl" and (
                translated.startswith("CM") or translated.startswith("J")
            ):
                translated = row[0]
            for alias in (row[i] for i in (0, 4, 6, 9)):
                if alias != "na":
                    mapping[alias] = translated

    def translate(key):
        """returns the corresponding mapped sequence name, but behavior when there is a KeyError depends on the "silent" setting"""
        try:
            return mapping[key]
        except KeyError:
            if silent:
                return key
            else:
                raise UnknownIdentifierError(
                    'sequence name "%s" not found in GRCh%s' % (key, assembly)
                )

    return translate


def separated_values(
    inf=None,
    assembly="38",
    target="refseq",
    silent=False,
    column=1,
    delimiter="\t",
    subformat=None,
    **kwargs,
):
    translate = make_translation(assembly, target, silent)
    if inf is None:
        inf = sys.stdin
    column = int(column) - 1
    # SAM uses "*" for unmapped/unpaired and "=" for "same as RNAME"
    sam_placeholders = {"*", "="} if subformat == "sam" else set()
    for line in inf:
        if subformat == "vcf":
            # special handling for header lines-- most pass-through, but translate the 'contig' lines
            if line.startswith("#"):
                if line.startswith("##contig=<"):
                    m = contig_pattern.match(line)
                    if m:
                        g = m.groups()
                        line = "##contig=<ID=%s%s\n" % (translate(g[0]), g[1])
                print(line, end="")
                continue

        if subformat == "sam":
            if line.startswith("@SQ"):
                row = [
                    "SN:%s" % translate(x[3:]) if x.startswith("SN:") else x
                    for x in line.rstrip().split("\t")
                ]
                print("\t".join(row))
                continue
            elif line.startswith("@"):
                print(line, end="")
                continue

        if subformat is not None and subformat.startswith("chain") and not line.startswith("chain"):
            print(line, end="")
            continue

        if not line.strip():
            print(line, end="")
            continue

        row = line.rstrip("\n").split(delimiter)
        try:
            if row[column] not in sam_placeholders:
                row[column] = translate(row[column])
            # handle the contig for the paired sequence in sam
            if "sam" == subformat and row[6] not in sam_placeholders:
                row[6] = translate(row[6])
            if "vcf" == subformat:
                row[4] = breakend_pattern.sub(
                    lambda m: "%s%s:%s%s" % (m[1], translate(m[2]), m[3], m[1]),
                    row[4],
                )
        except IndexError:
            print(line, end="")
            continue
        print(delimiter.join(row))


def fasta(inf=None, assembly="38", target="refseq", silent=False, **kwargs):
    translate = make_translation(assembly, target, silent)
    if inf is None:
        inf = sys.stdin
    for line in inf:
        if line.startswith(">"):
            old_identifier = line[1:].split()[0]
            translated_line = ">%s%s" % (
                translate(old_identifier),
                line[(len(old_identifier) + 1) :],
            )
            print(translated_line, end="")
        else:
            print(line, end="")


def cli(args=None):
    parser = argparse.ArgumentParser(
        description="Change chromosome names to/from accessions"
    )
    parent_parser = argparse.ArgumentParser(add_help=False)
    parent_parser.add_argument(
        "--assembly",
        "-a",
        action="store",
        help="GRCh assembly version",
        default="38",
        choices=("37", "38"),
    )
    parent_parser.add_argument(
        "--silent",
        "-s",
        action="store_true",
        help="silently pass through identifiers that are not recognized (otherwise throw exception)",
    )
    parent_parser.add_argument(
        "--target",
        "-t",
        action="store",
        default="refseq",
        help="target naming system",
        choices=("ensembl", "genbank", "refseq", "ucsc"),
    )

    subparsers = parser.add_subparsers(dest="format", required=True)

    parser_tsv = subparsers.add_parser(
        "tsv",
        parents=[parent_parser],
        help="Generic tab-separated (or other separated...) values formats, useful for BED files and the like",
    )
    parser_tsv.add_argument(
        "--column",
        "-c",
        action="store",
        default="1",
        help="column (1-based) to look for the chromosome in, default = 1",
    )
    parser_tsv.add_argument(
        "--delimiter",
        "-d",
        action="store",
        default="\t",
        help="column delimiter, default is <TAB>",
    )
    parser_tsv.set_defaults(func=separated_values)

    parser_fasta = subparsers.add_parser(
        "fasta",
        parents=[parent_parser],
        help="FASTA or similar formats (e.g., with header lines starting with '>')",
    )
    parser_fasta.set_defaults(func=fasta)

    parser_vcf = subparsers.add_parser(
        "vcf",
        parents=[parent_parser],
        help="Variant Call File format (space/tab delimited, but with special headers)"
    )
    parser_vcf.set_defaults(
        func=separated_values, delimiter="\t", column=1, subformat="vcf"
    )

    parser_sam = subparsers.add_parser(
        "sam",
        parents=[parent_parser],
        help="Sequence Alignment Map file format (like TSV, but special header and handling of paired sequence)",
    )
    parser_sam.set_defaults(
        func=separated_values, delimiter="\t", column=3, subformat="sam"
    )

    parser_chaintarget = subparsers.add_parser(
        "chaintarget",
        parents=[parent_parser],
        help="LiftOver chain file, translating target names (tName, 3rd field of chain lines)"
    )
    parser_chaintarget.set_defaults(
        func=separated_values, delimiter=" ", column=3, subformat="chain"
    )

    parser_chainquery = subparsers.add_parser(
        "chainquery",
        parents=[parent_parser],
        help="LiftOver chain file, translating query names (qName, 8th field of chain lines)"
    )
    parser_chainquery.set_defaults(
        func=separated_values, delimiter=" ", column=8, subformat="chain"
    )

    args = parser.parse_args(args)
    try:
        args.func(**vars(args))
    except UnknownIdentifierError as e:
        sys.stdout.flush()
        parser.exit(
            1,
            "%s: error: %s (use --assembly to pick the matching assembly, "
            "or --silent to pass unrecognized names through unchanged)\n"
            % (parser.prog, e),
        )
    except BrokenPipeError:
        # downstream reader (e.g., head) exited early; point stdout at devnull
        # so the interpreter's final flush doesn't raise again
        os.dup2(os.open(os.devnull, os.O_WRONLY), sys.stdout.fileno())
        sys.exit(1)


if "__main__" == __name__:
    cli()
