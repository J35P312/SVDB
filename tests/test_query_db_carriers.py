"""Regression tests for issue #114: query --db must not count no-call GTs as carriers."""

import subprocess
import sys

import pytest

SVDB = [sys.executable, "-m", "svdb"]

VCF_HEADER = """\
##fileformat=VCFv4.2
##ALT=<ID=DEL,Description="Deletion">
##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">
##INFO=<ID=END,Number=1,Type=Integer,Description="End position">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
"""


def run(*args):
    r = subprocess.run(SVDB + list(args), capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return r.stdout


def occ_frq_by_id(vcf_text):
    """Map record ID -> (OCC, FRQ) strings (or (None, None) if not annotated)."""
    out = {}
    for line in vcf_text.splitlines():
        if not line or line.startswith("#"):
            continue
        fields = line.split("\t")
        info = dict(kv.split("=", 1) for kv in fields[7].split(";") if "=" in kv)
        out[fields[2]] = (info.get("OCC"), info.get("FRQ"))
    return out


@pytest.fixture
def carrier_vcfs(tmp_path):
    """Build a 3-sample DB VCF covering carrier, ref, and no-call GTs, plus a matching query VCF."""
    db_vcf = tmp_path / "db.vcf"
    query_vcf = tmp_path / "query.vcf"

    db_records = [
        # 1 carrier (0/1), 2 no-calls (./.)
        "chr1\t1000\tdel_nocall\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=2000\tGT\t0/1\t./.\t./.",
        # 2 carriers (1|0 and ./1), 1 missing (.)
        "chr1\t10000\tdel_phased_partial\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=11000\tGT\t1|0\t./1\t.",
        # 1 haploid carrier (1), 1 haploid ref (0), 1 phased ref (0|0)
        "chr1\t20000\tdel_haploid\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=21000\tGT\t1\t0\t0|0",
        # 0 carriers: ./. , .|. , 0/.
        "chr1\t30000\tdel_none\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=31000\tGT\t./.\t.|.\t0/.",
        # 1 multiallelic carrier (0/2), 2 non-carriers (0/0, ./0)
        "chr1\t40000\tdel_multialt\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=41000\tGT\t0/2\t0/0\t./0",
    ]
    query_records = [
        "chr1\t1000\tdel_nocall\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=2000\tGT\t0/1",
        "chr1\t10000\tdel_phased_partial\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=11000\tGT\t0/1",
        "chr1\t20000\tdel_haploid\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=21000\tGT\t0/1",
        "chr1\t30000\tdel_none\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=31000\tGT\t0/1",
        "chr1\t40000\tdel_multialt\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=41000\tGT\t0/1",
    ]

    db_vcf.write_text(
        VCF_HEADER
        + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\n"
        + "\n".join(db_records)
        + "\n"
    )
    query_vcf.write_text(
        VCF_HEADER
        + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tQ1\n"
        + "\n".join(query_records)
        + "\n"
    )
    return db_vcf, query_vcf


def test_query_db_excludes_nocall_and_ref_genotypes(carrier_vcfs):
    db_vcf, query_vcf = carrier_vcfs
    res = occ_frq_by_id(run("--query", "--query_vcf", str(query_vcf), "--db", str(db_vcf)))

    assert res["del_nocall"] == ("1", str(1 / 3))
    assert res["del_phased_partial"] == ("2", str(2 / 3))
    assert res["del_haploid"] == ("1", str(1 / 3))
    assert res["del_none"] == (None, None)
    assert res["del_multialt"] == ("1", str(1 / 3))


def test_query_db_matches_sqdb_on_nocalls_and_phased_ref(carrier_vcfs, tmp_path):
    db_vcf, query_vcf = carrier_vcfs
    # Give every sample at least one carrier site so sqdb db_size == 3
    db_with_all_samples = tmp_path / "db_all.vcf"
    db_with_all_samples.write_text(
        db_vcf.read_text()
        + "chr1\t90000\tdel_anchor\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=91000\tGT\t0/1\t0/1\t0/1\n"
    )

    prefix = tmp_path / "cohort"
    run("--build", "--files", str(db_with_all_samples), "--prefix", str(prefix))

    vcf_res = occ_frq_by_id(
        run("--query", "--query_vcf", str(query_vcf), "--db", str(db_with_all_samples))
    )
    sqdb_res = occ_frq_by_id(
        run("--query", "--query_vcf", str(query_vcf), "--sqdb", f"{prefix}.db")
    )
    assert vcf_res == sqdb_res
