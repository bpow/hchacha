import hchacha
import pytest
import subprocess
import sys
from io import StringIO
from pathlib import Path

DATADIR = Path(__file__).parent.resolve() / "data"


def test_fasta(capsys):
    fastas = {}
    for f in DATADIR.glob('*.fasta'):
        with open(f) as inf:
            fastas[f.stem] = inf.read()

    for from_scheme, data in fastas.items():
        for target_scheme in fastas:
            hchacha.fasta(inf=StringIO(data), target=target_scheme)
            out, err = capsys.readouterr()
            assert out == fastas[target_scheme]

@pytest.mark.parametrize("subcommand,field", [("chaintarget", 2), ("chainquery", 7)])
def test_chain_columns(subcommand, field, capsys, monkeypatch):
    chain = "chain 1000 chr1 248956422 + 0 100 chr2 242193529 + 0 100 1\n100\n\n"
    monkeypatch.setattr("sys.stdin", StringIO(chain))
    hchacha.cli([subcommand, "-t", "refseq"])
    header = capsys.readouterr().out.splitlines()[0].split()
    expected = {2: "NC_000001.11", 7: "NC_000002.12"}[field]
    assert header[field] == expected


def test_sam_placeholders(capsys):
    sam = (
        "r1\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\n"
        "r2\t1\tchr1\t100\t60\t4M\t=\t200\t0\tACGT\tIIII\n"
        "r3\t1\tchr1\t100\t60\t4M\tchr2\t200\t0\tACGT\tIIII\n"
    )
    hchacha.separated_values(inf=StringIO(sam), column=3, subformat="sam")
    rows = [line.split("\t") for line in capsys.readouterr().out.splitlines()]
    assert [r[2] for r in rows] == ["*", "NC_000001.11", "NC_000001.11"]
    assert [r[6] for r in rows] == ["*", "=", "NC_000002.12"]


def test_na_is_not_a_name():
    translate = hchacha.make_translation(target="refseq")
    with pytest.raises(hchacha.UnknownIdentifierError):
        translate("na")
    assert translate("KI270825.1") == "NT_187580.1"


def test_vcf(capsys):
    vcf = (
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=248956422>\n"
        "##contig=<ID=chrX>\n"
        '##INFO=<ID=DP,Number=1,Type=Integer,Description="chr1 depth">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr1\t100\tchr1_var\tA\tG\t50\tPASS\tDP=10\n"
        "chrX\t200\t.\tC\tT\t50\tPASS\tDP=5\n"
    )
    hchacha.separated_values(inf=StringIO(vcf), subformat="vcf")
    assert capsys.readouterr().out == (
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=NC_000001.11,length=248956422>\n"
        "##contig=<ID=NC_000023.11>\n"
        '##INFO=<ID=DP,Number=1,Type=Integer,Description="chr1 depth">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "NC_000001.11\t100\tchr1_var\tA\tG\t50\tPASS\tDP=10\n"
        "NC_000023.11\t200\t.\tC\tT\t50\tPASS\tDP=5\n"
    )


def test_vcf_unknown_contig(capsys):
    with pytest.raises(hchacha.UnknownIdentifierError):
        hchacha.separated_values(inf=StringIO("##contig=<ID=chrNope>\n"), subformat="vcf")
    hchacha.separated_values(inf=StringIO("chrNope\t1\n"), subformat="vcf", silent=True)
    assert capsys.readouterr().out == "chrNope\t1\n"


def test_cli_unknown_identifier_message(capsys, monkeypatch):
    monkeypatch.setattr("sys.stdin", StringIO("chrNope\t1\n"))
    with pytest.raises(SystemExit) as exc:
        hchacha.cli(["vcf"])
    assert exc.value.code == 1
    err = capsys.readouterr().err
    assert 'sequence name "chrNope" not found in GRCh38' in err
    assert "Traceback" not in err


@pytest.mark.parametrize(
    "alt,expected",
    [
        ("G]chr17:198982]", "G]NC_000017.11:198982]"),
        ("]chr13:123456]T", "]NC_000013.11:123456]T"),
        ("[chr17:198983[A", "[NC_000017.11:198983[A"),
        ("A[chr13:123457[", "A[NC_000013.11:123457["),
        ("G]chr17:198982],C[chrX:5[", "G]NC_000017.11:198982],C[NC_000023.11:5["),
        ("T,G]chr2:10]", "T,G]NC_000002.12:10]"),
        ("]<ctg1>:5]T", "]<ctg1>:5]T"),
        ("<DEL>", "<DEL>"),
        ("G.", "G."),
        ("ACGT", "ACGT"),
    ],
)
def test_vcf_breakends(alt, expected, capsys):
    hchacha.separated_values(inf=StringIO("chr1\t100\t.\tG\t%s\t50\tPASS\t.\n" % alt), subformat="vcf")
    assert capsys.readouterr().out.split("\t")[4] == expected


def test_vcf_breakend_name_with_colons(capsys):
    alt = "G]HLA-A*01:01:01:01:100]"
    vcf = "chr1\t100\t.\tG\t%s\t50\tPASS\t.\n" % alt
    with pytest.raises(hchacha.UnknownIdentifierError, match=r'"HLA-A\*01:01:01:01"'):
        hchacha.separated_values(inf=StringIO(vcf), subformat="vcf")
    hchacha.separated_values(inf=StringIO(vcf), subformat="vcf", silent=True)
    assert capsys.readouterr().out.split("\t")[4] == alt


@pytest.mark.parametrize(
    "options,data,expected",
    [
        ([], "chr1\t100\t200\tname\n", "NC_000001.11\t100\t200\tname\n"),
        (["-c", "2", "-d", ","], "x,chrX,5\n", "x,NC_000023.11,5\n"),
        (["-t", "ucsc", "-a", "37"], "NC_000001.10\t1\n", "chr1\t1\n"),
        ([], "\n", "\n"),
        (["-c", "3"], "chr1\t5\n", "chr1\t5\n"),  # too few columns: passed through
    ],
)
def test_tsv(options, data, expected, capsys, monkeypatch):
    monkeypatch.setattr("sys.stdin", StringIO(data))
    hchacha.cli(["tsv", *options])
    assert capsys.readouterr().out == expected


def test_cli_requires_subcommand(capsys):
    with pytest.raises(SystemExit) as exc:
        hchacha.cli([])
    assert exc.value.code == 2


def test_cli_broken_pipe(tmp_path):
    infile = tmp_path / "in.tsv"
    infile.write_text("chr1\t1\n" * 100000)
    with open(infile) as stdin:
        proc = subprocess.Popen(
            [sys.executable, "-c", "import hchacha; hchacha.cli(['tsv'])"],
            stdin=stdin, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
        )
        assert proc.stdout.readline() == "NC_000001.11\t1\n"
        proc.stdout.close()
        stderr = proc.stderr.read()
        proc.wait()
    assert proc.returncode == 1
    assert stderr == ""
