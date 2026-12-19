import hchacha
import pytest
from io import StringIO
from textwrap import dedent
from pathlib import Path

DATADIR = Path(__file__).parent.resolve() / "data"


def test_version():
    print(__file__)
    print(Path(__file__).parent)
    assert hchacha.__version__ == '0.1.0'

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
    with pytest.raises(Exception):
        translate("na")
    assert translate("KI270825.1") == "NT_187580.1"
