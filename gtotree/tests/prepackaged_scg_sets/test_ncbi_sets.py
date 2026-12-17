"""
The NCBI-taxonomy (eukaryotic) sets through the two maintainer scripts:
plan-scg-sets.py's [[ncbi_sets]] blocks, and publish-scg-sets.py carrying a set's
reference proteins and NCBI provenance into the info table and the upload script.
"""

import csv
import importlib.util
from pathlib import Path
from types import SimpleNamespace

import pytest  # type: ignore

from gtotree.utils.hmms.ref_proteins import HMM_MD5_TAG, file_md5

REPO_ROOT = Path(__file__).resolve().parents[3]
CREATION = REPO_ROOT / "hmm_sets" / "creation"


def _load(name, filename):
    path = CREATION / filename
    if not path.is_file():
        pytest.skip(f"script not found at {path}")
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="module")
def planner():
    return _load("plan_scg_sets", "plan-scg-sets.py")


@pytest.fixture(scope="module")
def publisher():
    return _load("publish_scg_sets", "publish-scg-sets.py")


################################################################################
# planning
################################################################################

# a fake NCBI pool: Fungi expands to two phyla, Ascomycota also stands alone
PHYLA = {"Ascomycota": ["GCF_1.1", "GCF_2.1", "GCF_3.1"], "Basidiomycota": ["GCF_4.1"]}


def fake_expand(source, taxa, ncbi_section=None):
    assert source == "ncbi"
    if taxa == ["Fungi"]:
        return list(PHYLA), ["Fungi -> its phyla"], {p.lower() for p in PHYLA}
    return list(taxa), [], set()


def fake_resolve(calls, domain="Eukaryota"):
    def resolve(source, taxon, derep_rank=None, ncbi_section=None, within_group=False):
        calls.append((taxon, derep_rank, ncbi_section, within_group))
        found = PHYLA[taxon]
        warnings = ["kept its single best genome"] if taxon == "Basidiomycota" else []
        return found, SimpleNamespace(resolved_rank="phylum", warnings=warnings,
                                      rows=[{"domain": domain} for _ in found])
    return resolve


def test_a_group_set_counts_with_the_builds_own_selector(planner):
    calls = []
    config = {"ncbi_sets": [{"name": "Fungi", "target": "Fungi",
                             "ncbi_section": "refseq", "derep_rank": "genus"}]}
    [fungi] = planner.plan_ncbi_sets(config, expand=fake_expand,
                                     resolve=fake_resolve(calls))
    assert fungi.n_input == 4
    assert fungi.rank == "group"
    assert fungi.domain == "Eukaryota"
    assert fungi.source == "ncbi"
    assert fungi.write_ref_proteins
    assert fungi.breakdown == [("Ascomycota", 3), ("Basidiomycota", 1)]
    # each phylum resolved as the build does: genus derep, RefSeq, within the group
    assert calls == [("Ascomycota", "genus", "refseq", True),
                     ("Basidiomycota", "genus", "refseq", True)]
    assert fungi.flags == ["Basidiomycota: kept its single best genome"]


def test_a_single_taxon_set_takes_its_own_rank(planner):
    config = {"ncbi_sets": [{"name": "Ascomycota"}]}
    [asco] = planner.plan_ncbi_sets(config, expand=fake_expand,
                                    resolve=fake_resolve([]))
    assert asco.rank == "phylum"
    assert asco.taxa == ["Ascomycota"]
    assert asco.breakdown == []
    assert asco.derep_rank == "genus" and asco.ncbi_section == "refseq"


def test_a_prokaryotic_ncbi_set_gets_no_reference_proteins(planner):
    config = {"ncbi_sets": [{"name": "Ascomycota"}]}
    [s] = planner.plan_ncbi_sets(config, expand=fake_expand,
                                 resolve=fake_resolve([], domain="Bacteria"))
    assert not s.write_ref_proteins


def test_no_ncbi_block_plans_nothing(planner):
    assert planner.plan_ncbi_sets({}, expand=fake_expand, resolve=fake_resolve([])) == []


def _fungi_plan(planner):
    config = {"ncbi_sets": [{"name": "Fungi", "target": "Fungi"}]}
    return planner.plan_ncbi_sets(config, expand=fake_expand, resolve=fake_resolve([]))


def test_the_build_line_uses_ncbi_and_writes_reference_proteins(planner, tmp_path):
    script = tmp_path / "build.sh"
    planner.write_build_script(str(script), _fungi_plan(planner),
                               {"min_completeness": 90.0, "max_contamination": 5.0},
                               "out")
    [line] = [l for l in script.read_text().splitlines()
              if l.startswith("gtt gen-scg-hmms")]
    assert '-w "Fungi" --source ncbi --ncbi-section refseq' in line
    assert "--write-ref-proteins" in line
    assert "--derep-rank genus" in line
    # GTDB's CheckM floor doesn't apply, and a group refuses --target-rank
    assert "--min-completeness" not in line and "--target-rank" not in line
    assert line.endswith('-o "$OUT_ROOT/Fungi"')


def test_the_plan_table_records_source_and_data_version(planner, tmp_path):
    table = tmp_path / "plan.tsv"
    planner.write_plan_table(str(table), _fungi_plan(planner),
                             {"gtdb": "r232", "ncbi": "Dec 09, 2026"})
    [row] = csv.DictReader(table.open(), delimiter="\t")
    assert row["set_name"] == "Fungi" and row["taxon"] == "Fungi"
    assert row["rank"] == "group" and row["domain"] == "Eukaryota"
    assert row["source"] == "ncbi" and row["data_version"] == "Dec 09, 2026"
    assert row["n_input_genomes"] == "4"


def test_the_report_lists_the_phyla_of_a_group(planner, tmp_path):
    report = tmp_path / "report.txt"
    planner.write_report(str(report), _fungi_plan(planner), {}, [], [], [], {
        "date": "2026-12-17", "gtdb_version": "r232", "parquet": "p", "config": "c",
        "min_completeness": 90.0, "max_contamination": 5.0,
        "ncbi_date": "Dec 09, 2026"})
    text = report.read_text()
    assert "NCBI table:    retrieved Dec 09, 2026" in text
    assert "Fungi: -w Fungi, refseq, domain Eukaryota, with reference proteins" in text
    assert "Basidiomycota" in text


################################################################################
# publishing
################################################################################

def _build_dir(root, name, refs="match"):
    d = root / name
    d.mkdir()
    (d / "SCG-targets-info.tsv").write_text(
        "pfam_id\tname\nPF00001\tGeneA\nPF00002\tGeneB\n")
    (d / "target-genomes.tsv").write_text("genome_id\nG1\nG2\nG3\n")
    (d / "pfam-version-used.txt").write_text("Pfam 39.0\n")
    hmm = d / f"{name}.hmm"
    hmm.write_text("HMMER3/f fake\n")
    if refs:
        md5 = file_md5(str(hmm)) if refs == "match" else "0" * 32
        (d / f"{name}-ref-proteins.faa").write_text(
            f">GeneA__G1 {HMM_MD5_TAG}{md5}\nMKV\n>GeneB__G2\nMKL\n")
    return d


def _plan_file(path, rows):
    cols = ["set_name", "rank", "domain", "parent", "derep_rank", "source",
            "data_version"]
    with open(path, "w") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join(r.get(c, "NA") for c in cols) + "\n")


FUNGI_PLAN = {"set_name": "Fungi", "rank": "group", "domain": "Eukaryota",
              "derep_rank": "genus", "source": "ncbi", "data_version": "Dec 09, 2026"}
BACT_PLAN = {"set_name": "Bacteria", "rank": "domain", "domain": "Bacteria",
             "derep_rank": "family", "source": "gtdb", "data_version": "r232"}


def _publish(publisher, monkeypatch, tmp_path, plan_rows):
    plan = tmp_path / "plan.tsv"
    _plan_file(plan, plan_rows)
    out = tmp_path / "publish"
    table = tmp_path / "info.tsv"
    monkeypatch.setattr("sys.argv", [
        "publish", "--build-root", str(tmp_path / "builds"), "--release-tag", "sets-r1",
        "--plan", str(plan), "--carried-forward", str(tmp_path / "none.tsv"),
        "--info-table", str(table), "--gtdb-release", "r232", "-o", str(out)])
    publisher.main()
    rows = {r["file"]: r for r in csv.DictReader(table.open(), delimiter="\t")}
    return rows, (out / "upload-scg-sets.sh").read_text()


def test_a_eukaryotic_set_publishes_its_reference_proteins(publisher, monkeypatch,
                                                           tmp_path):
    builds = tmp_path / "builds"
    builds.mkdir()
    _build_dir(builds, "Fungi")
    _build_dir(builds, "Bacteria", refs=None)
    rows, upload = _publish(publisher, monkeypatch, tmp_path, [FUNGI_PLAN, BACT_PLAN])

    fungi = rows["Fungi.hmm"]
    url = "https://github.com/AstrobioMike/GToTree/releases/download/sets-r1"
    assert fungi["ref_proteins_link"] == f"{url}/Fungi-ref-proteins.faa"
    assert fungi["domain"] == "Eukaryota" and fungi["rank"] == "group"
    assert fungi["ncbi_data_date"] == "Dec 09, 2026"
    assert fungi["gtdb_release"] == "NA"
    assert "Fungi-ref-proteins.faa" in upload

    bacteria = rows["Bacteria.hmm"]
    assert bacteria["ref_proteins_link"] == "NA"
    assert bacteria["gtdb_release"] == "r232" and bacteria["ncbi_data_date"] == "NA"


def test_a_eukaryotic_set_without_reference_proteins_is_not_published(
        publisher, monkeypatch, tmp_path, capsys):
    builds = tmp_path / "builds"
    builds.mkdir()
    _build_dir(builds, "Fungi", refs=None)
    _build_dir(builds, "Bacteria", refs=None)
    rows, upload = _publish(publisher, monkeypatch, tmp_path, [FUNGI_PLAN, BACT_PLAN])
    assert "Fungi.hmm" not in rows and "Fungi.hmm" not in upload
    assert "--write-ref-proteins" in capsys.readouterr().out


def test_reference_proteins_from_another_build_are_caught(publisher, monkeypatch,
                                                          tmp_path, capsys):
    builds = tmp_path / "builds"
    builds.mkdir()
    _build_dir(builds, "Fungi", refs="other")
    _build_dir(builds, "Bacteria", refs=None)
    rows, _ = _publish(publisher, monkeypatch, tmp_path, [FUNGI_PLAN, BACT_PLAN])
    assert "Fungi.hmm" not in rows
    assert "built with a different HMM" in capsys.readouterr().out


def test_carried_forward_rows_keep_a_reference_protein_link(publisher, tmp_path):
    carried = tmp_path / "carried.tsv"
    carried.write_text("file\tref_proteins_link\tncbi_data_date\n"
                       "Old.hmm\thttps://x/Old-ref-proteins.faa\tJan 01, 2026\n")
    [row] = publisher.read_carried_forward(str(carried))
    assert row["ref_proteins_link"] == "https://x/Old-ref-proteins.faa"
    assert row["ncbi_data_date"] == "Jan 01, 2026"
