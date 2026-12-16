"""Merge header for input VCFs with their own VARID INFO field, e.g. ExpansionHunter.

SVDB writes its own VARID and set INFO fields, and replaces the input definitions of them. With
--no_tag/--notag it writes neither, so the input VARID values are kept, and their input header
definitions must be kept too.
"""

import subprocess
import sys

import pytest

SVDB = [sys.executable, "-m", "svdb"]

EXPANSION_HUNTER_VCF = """##fileformat=VCFv4.1
##contig=<ID=4,length=190214555>
##ALT=<ID=STR20,Description="Allele comprised of 20 repeat units">
##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">
##INFO=<ID=END,Number=1,Type=Integer,Description="End position of the variant">
##INFO=<ID=REF,Number=1,Type=Integer,Description="Reference copy number">
##INFO=<ID=RU,Number=1,Type=String,Description="Repeat unit in the reference orientation">
##INFO=<ID=VARID,Number=1,Type=String,Description="Variant identifier as specified in the variant catalog">
##INFO=<ID=REPID,Number=1,Type=String,Description="Repeat identifier as specified in the variant catalog">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=REPCN,Number=1,Type=String,Description="Number of repeat units spanned by the allele">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}
4\t3074876\t.\tC\t<STR20>\t.\tPASS\tSVTYPE=STR;END=3074933;REF=19;RU=CAG;VARID=HTT;REPID=HTT\tGT:REPCN\t0/1:19/20
"""

INPUT_VARID_HEADER = (
    '##INFO=<ID=VARID,Number=1,Type=String,'
    'Description="Variant identifier as specified in the variant catalog">'
)
SVDB_VARID_HEADER = (
    '##INFO=<ID=VARID,Number=1,Type=String,Description="The variant ID of merged samples">'
)


@pytest.fixture()
def expansion_hunter_vcfs(tmp_path):
    vcfs = []
    for sample in ("child", "mother"):
        vcf = tmp_path / f"{sample}.vcf"
        vcf.write_text(EXPANSION_HUNTER_VCF.format(sample=sample))
        vcfs.append(str(vcf))
    return vcfs


def merged_header(*args):
    result = subprocess.run(SVDB + list(args), capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    lines = result.stdout.splitlines()
    header = [line for line in lines if line.startswith("##INFO=<ID=VARID,")]
    records = [line for line in lines if line and not line.startswith("#")]
    return header, records


@pytest.mark.parametrize("no_tag_option", ["--no_tag", "--notag"])
def test_merge_no_tag_keeps_input_varid_header(expansion_hunter_vcfs, no_tag_option):
    # GIVEN single sample ExpansionHunter VCFs with a VARID INFO field

    # WHEN merging them without SVDB tags
    header, records = merged_header("--merge", no_tag_option, "--vcf", *expansion_hunter_vcfs)

    # THEN the input VARID values are kept
    assert records
    assert all("VARID=HTT" in record.split("\t")[7].split(";") for record in records)
    # AND so is their input header definition
    assert header == [INPUT_VARID_HEADER]


def test_merge_replaces_input_varid_header(expansion_hunter_vcfs):
    # GIVEN single sample ExpansionHunter VCFs with a VARID INFO field

    # WHEN merging them with SVDB tags
    header, _ = merged_header("--merge", "--vcf", *expansion_hunter_vcfs)

    # THEN the VARID field is defined once, by SVDB
    assert header == [SVDB_VARID_HEADER]
