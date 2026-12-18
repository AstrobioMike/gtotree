"""
`-w Fungi` on the driver side: a group of phyla standing in for a rank (kingdom) the
assets don't carry (see tax_targets.GROUP_TARGETS)
"""

import types

import pyarrow as pa  # type: ignore
import pyarrow.parquet as pq  # type: ignore
import pytest  # type: ignore

from gtotree.utils.taxonomy.tax_ranks import RANKS, NA
from gtotree.utils.taxonomy.tax_targets import GROUP_TARGETS, group_target
import gtotree.utils.taxonomy.wanted_ref_tax as wrt
from gtotree.utils.taxonomy.wanted_ref_tax import (WantedRefTaxError,
                                                   expand_wanted_ref_tax,
                                                   resolve_wanted_ref_tax_accessions)

_EXTRA = ["assembly_level", "refseq_category", "checkm_completeness",
          "checkm_contamination", "genome_size", "genome_size_ungapped", "contig_count"]


def _rec(acc, lineage, level="Chromosome"):
    d = {"assembly_accession": acc, "assembly_level": level, "refseq_category": "",
         "checkm_completeness": NA, "checkm_contamination": NA,
         "genome_size": "30000000", "genome_size_ungapped": "30000000",
         "contig_count": "20"}
    for i, r in enumerate(RANKS):
        d[r] = lineage[i]
    return d


_RECORDS = [
    _rec("GCF_000000001.1", ("Eukaryota", "Ascomycota", "Sordariomycetes", "Hypocreales",
                             "Nectriaceae", "Fusarium", "Fusarium sp1")),
    _rec("GCF_000000002.1", ("Eukaryota", "Ascomycota", "Eurotiomycetes", "Eurotiales",
                             "Aspergillaceae", "Aspergillus", "Aspergillus sp1")),
    _rec("GCF_000000003.1", ("Eukaryota", "Basidiomycota", "Agaricomycetes", "Agaricales",
                             "Agaricaceae", "Agaricus", "Agaricus sp1")),
    # only in GenBank, so `--ncbi-section refseq` can't reach it
    _rec("GCA_000000004.1", ("Eukaryota", "Chytridiomycota", "Chytridiomycetes",
                             "Chytridiales", "Chytridiaceae", "Chytridium",
                             "Chytridium sp1")),
    # NCBI assigns no class to any Microsporidia, so dereplicating by class keeps none
    _rec("GCF_000000005.1", ("Eukaryota", "Microsporidia", NA, NA, "Encephalitozoonidae",
                             "Encephalitozoon", "Encephalitozoon sp1")),
    # a eukaryote that isn't a fungus, and a bacterium
    _rec("GCF_000000006.1", ("Eukaryota", "Chordata", "Mammalia", "Primates", "Hominidae",
                             "Homo", "Homo sapiens")),
    _rec("GCF_000000007.1", ("Bacteria", "Bphy", "Bclass", "Bord", "Bfam", "Bgen",
                             "Bgen sp1"), level="Complete Genome"),
]


@pytest.fixture
def assets(tmp_path, monkeypatch):
    path = tmp_path / "ncbi-data.parquet"
    keys = ["assembly_accession"] + list(RANKS) + _EXTRA
    pq.write_table(pa.table({k: pa.array([r[k] for r in _RECORDS], type=pa.string())
                             for k in keys}), str(path))
    ncbi = str(path)
    monkeypatch.setitem(wrt._SOURCE_ASSETS, "ncbi", ("ncbi", lambda: ncbi))
    monkeypatch.setattr(wrt, "ncbi_data_table_path", lambda: ncbi)
    return types.SimpleNamespace(ncbi=ncbi)


class TestGroupTarget:

    @pytest.mark.parametrize("value", ["Fungi", "fungi", " FUNGI "])
    def test_recognizes_fungi_in_any_casing(self, value):
        assert group_target(value) is GROUP_TARGETS["fungi"]

    @pytest.mark.parametrize("value", ["Ascomycota", "all", "", None])
    def test_leaves_everything_else_alone(self, value):
        assert group_target(value) is None

    def test_the_fungal_phyla_are_eukaryotic_and_listed_once(self):
        fungi = GROUP_TARGETS["fungi"]
        assert fungi.domain == "Eukaryota"
        assert len(set(fungi.phyla)) == len(fungi.phyla)


class TestFungiExpansion:

    def test_expands_to_the_fungal_phyla_in_the_asset_only(self, assets):
        taxa, notes, _optional = expand_wanted_ref_tax("ncbi", ["Fungi"],
                                                       ncbi_section="both")
        assert taxa == ["Ascomycota", "Basidiomycota", "Chytridiomycota",
                        "Microsporidia"]
        assert len(notes) == 1
        assert "`-w Fungi` was expanded to its 4 phyla" in notes[0]

    def test_phyla_outside_the_ncbi_section_are_left_out(self, assets):
        """
        A phylum with nothing in the pool would stop the run as an empty selection
        """
        taxa, _notes, _optional = expand_wanted_ref_tax("ncbi", ["Fungi"],
                                                        ncbi_section="refseq")
        assert "Chytridiomycota" not in taxa
        assert "Ascomycota" in taxa

    def test_assembly_levels_narrow_the_phyla_too(self, assets):
        with pytest.raises(WantedRefTaxError, match="None of the Fungi phyla"):
            expand_wanted_ref_tax("ncbi", ["Fungi"], ncbi_section="both",
                                  assembly_levels=["Complete Genome"])

    def test_gtdb_has_no_fungi(self, assets):
        with pytest.raises(WantedRefTaxError, match="--source ncbi"):
            expand_wanted_ref_tax("gtdb", ["Fungi"])

    def test_a_phylum_named_as_well_is_kept_once_and_isnt_optional(self, assets):
        taxa, _notes, optional = expand_wanted_ref_tax(
            "ncbi", ["Fungi", "Ascomycota", "Bphy"], ncbi_section="both")
        assert taxa.count("Ascomycota") == 1
        assert "Bphy" in taxa
        assert "ascomycota" not in optional
        assert "basidiomycota" in optional
        assert "bphy" not in optional


class TestEmptyGroupPhylum:

    def test_a_groups_phylum_with_no_classes_keeps_its_best_genome(self, assets):
        accessions, selection = resolve_wanted_ref_tax_accessions(
            "ncbi", "Microsporidia", ncbi_section="both", derep_rank="auto",
            within_group=True)
        assert accessions == ["GCF_000000005.1"]
        assert selection.warnings == [
            "No 'Microsporidia' genome had a class assigned, so its single best "
            "genome was kept instead of one per class."]

    def test_a_groups_phylum_with_nothing_at_all_is_left_out_with_a_note(self, assets):
        accessions, selection = resolve_wanted_ref_tax_accessions(
            "ncbi", "Microsporidia", ncbi_section="both", derep_rank="auto",
            exclude_cores={"000000005"}, within_group=True)
        assert accessions == []
        assert any("'Microsporidia' was left out" in w for w in selection.warnings)

    def test_named_on_its_own_it_still_stops_the_run(self, assets):
        with pytest.raises(WantedRefTaxError):
            resolve_wanted_ref_tax_accessions("ncbi", "Microsporidia",
                                              ncbi_section="both", derep_rank="auto")


def test_a_groups_phyla_get_no_per_phylum_size_advice(assets):
    """
    "Only N genomes selected" for each phylum would be repeated per phylum and read as
    the size of the whole `-w Fungi` selection
    """
    _accessions, named = resolve_wanted_ref_tax_accessions(
        "ncbi", "Basidiomycota", ncbi_section="both", derep_rank="auto",
        building_tree=True)
    _accessions, grouped = resolve_wanted_ref_tax_accessions(
        "ncbi", "Basidiomycota", ncbi_section="both", derep_rank="auto",
        building_tree=True, within_group=True)
    assert any("reference genome(s) selected" in w for w in named.warnings)
    assert not any("reference genome(s) selected" in w for w in grouped.warnings)


class TestQualityFloorOnEukaryotes:
    """NCBI records checkm values for virtually no eukaryotes, so a floor on a `-w`
    that reaches them stops up front instead of emptying (or quietly thinning) the
    selection"""

    def test_names_the_eukaryotic_targets_as_given(self, assets):
        assert wrt.eukaryotic_targets("ncbi", ["Fungi", "Ascomycota", "Bphy",
                                               "Homo sapiens"]) == [
            "Fungi", "Ascomycota", "Homo sapiens"]

    def test_all_counts_when_the_table_holds_eukaryotes(self, assets):
        assert wrt.eukaryotic_targets("ncbi", ["all"]) == ["all"]

    def test_gtdb_never_reaches_eukaryotes(self, assets):
        assert wrt.eukaryotic_targets("gtdb", ["Fungi", "Ascomycota"]) == []

    def test_an_unknown_taxon_is_left_for_the_selection_to_report(self, assets):
        assert wrt.eukaryotic_targets("ncbi", ["Nonexistentium"]) == []

    @pytest.mark.parametrize("floor", [{"min_completeness": 90},
                                       {"max_contamination": 5}])
    def test_a_floor_on_a_eukaryotic_target_stops(self, assets, floor):
        with pytest.raises(WantedRefTaxError, match="'Fungi'"):
            wrt.check_quality_floor_targets("ncbi", ["Fungi"], **floor)

    def test_a_mixed_run_stops_and_names_only_the_eukaryotes(self, assets):
        with pytest.raises(WantedRefTaxError) as err:
            wrt.check_quality_floor_targets("ncbi", ["Bphy", "Ascomycota"],
                                            min_completeness=90, max_contamination=5)
        message = str(err.value)
        assert "'Ascomycota'" in message and "Bphy" not in message
        assert "`--min-completeness` and `--max-contamination`" in message

    def test_prokaryotes_alone_pass(self, assets):
        wrt.check_quality_floor_targets("ncbi", ["Bphy"], min_completeness=90)

    def test_no_floor_no_check(self, assets, monkeypatch):
        monkeypatch.setattr(wrt, "eukaryotic_targets",
                            lambda *a, **k: pytest.fail("shouldn't look"))
        wrt.check_quality_floor_targets("ncbi", ["Fungi"])

    def test_gen_scg_hmms_stops_before_selecting_anything(self, assets, monkeypatch):
        from gtotree.utils.misc import general
        monkeypatch.setattr(wrt, "resolve_wanted_ref_tax_accessions",
                            lambda *a, **k: pytest.fail("selection ran"))
        args = types.SimpleNamespace(source="ncbi", wanted_ref_tax=["Fungi"],
                                     ncbi_section="refseq", min_completeness=50,
                                     max_contamination=None, target_rank=None,
                                     target_domain=None, exclusion_list=None)
        with pytest.raises(WantedRefTaxError, match="virtually no eukaryotes"):
            general.resolve_input_genomes(args, None, RuntimeError)
