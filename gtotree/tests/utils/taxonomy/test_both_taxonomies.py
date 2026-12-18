"""
`-D` and `-t` together: GTDB's lineage for the genomes GTDB has, NCBI's for the rest
(e.g., eukaryotes), as when GTDB and NCBI accessions are combined into one `-a` list.
"""
import types

import pytest # type: ignore

from gtotree.utils.gtdb.get_gtdb_data import PARQUET_FILENAME as GTDB_PARQUET
from gtotree.utils.ncbi.get_ncbi_assembly_data import PARQUET_FILENAME as NCBI_PARQUET
import gtotree.utils.gtdb.handle_gtdb_tax_info as gtdb_mod
import gtotree.utils.ncbi.handle_ncbi_tax_info as ncbi_mod
from gtotree.utils.misc.summary_info import add_tax_info
from gtotree.tests.utils.gtdb.test_handle_gtdb_tax_info import _write_mock_gtdb
from gtotree.tests.utils.ncbi.test_handle_ncbi_tax_info import _write_mock_ncbi

ECOLI = "GCF_000005845.2"
YEAST = "GCF_000146045.2"


class _RunData:
    def __init__(self, accs):
        self._accs = accs
        self.mapping_dict = {}
        self.tax_info_dict = {}
        self.tmp_dir = "/tmp"

    def remaining_ncbi_accs(self):
        return self._accs


def _args(**overrides):
    args = types.SimpleNamespace(lineage="Domain,Phylum,Genus,Species",
                                 add_gtdb_tax=True, add_ncbi_tax=True)
    for key, value in overrides.items():
        setattr(args, key, value)
    return args


@pytest.fixture
def tables(tmp_path, monkeypatch):
    monkeypatch.setenv("GTDB_DIR", str(tmp_path))
    monkeypatch.setenv("NCBI_ASSEMBLY_DATA_DIR", str(tmp_path))
    _write_mock_gtdb(tmp_path / GTDB_PARQUET, [
        ("GCA_000005845.2",
         ("Bacteria", "Pseudomonadota", "Gammaproteobacteria", "Enterobacterales",
          "Enterobacteriaceae", "Escherichia", "Escherichia coli")),
    ])
    _write_mock_ncbi(tmp_path / NCBI_PARQUET, [
        (ECOLI,
         ("Bacteria", "Proteobacteria", "Gammaproteobacteria", "Enterobacterales",
          "Enterobacteriaceae", "Escherichia", "Escherichia coli"), "strain=K-12"),
        (YEAST,
         ("Eukaryota", "Ascomycota", "Saccharomycetes", "Saccharomycetales",
          "Saccharomycetaceae", "Saccharomyces", "Saccharomyces cerevisiae"),
         "strain=S288C"),
    ])


def _label_both(accs, args=None):
    """ the order the main program and `gtt update-headers` run them in """
    args = args or _args()
    run_data = _RunData(accs)
    run_data = gtdb_mod.update_mapping_dict_with_gtdb_tax_info(args, run_data)
    run_data = ncbi_mod.update_mapping_dict_with_ncbi_tax_info(args, run_data)
    return run_data


def test_gtdb_labels_what_it_has_and_ncbi_the_rest(tables):
    run_data = _label_both([ECOLI, YEAST])
    assert run_data.mapping_dict[ECOLI] == f"{ECOLI}_Bacteria_Pseudomonadota_Escherichia_coli"
    assert run_data.mapping_dict[YEAST] == \
        f"{YEAST}_Eukaryota_Ascomycota_Saccharomyces_cerevisiae"


def test_each_genomes_lineage_and_source_are_kept_for_the_summary(tables):
    run_data = _label_both([ECOLI, YEAST])
    assert run_data.tax_info_dict[ECOLI]["phylum"] == "Pseudomonadota"
    assert run_data.tax_info_dict[ECOLI]["source"] == "GTDB"
    assert run_data.tax_info_dict[YEAST]["phylum"] == "Ascomycota"
    assert run_data.tax_info_dict[YEAST]["source"] == "NCBI"


def test_strain_is_only_on_the_ncbi_labels(tables):
    run_data = _label_both([ECOLI, YEAST], _args(lineage="Genus,Species,Strain"))
    assert run_data.mapping_dict[ECOLI] == f"{ECOLI}_Escherichia_coli"
    assert run_data.mapping_dict[YEAST] == f"{YEAST}_Saccharomyces_cerevisiae_S288C"


def test_the_summary_table_says_which_taxonomy_each_row_is_from(tables):
    import pandas as pd # type: ignore
    run_data = _label_both([ECOLI, YEAST])
    df = add_tax_info(pd.DataFrame({"genome_id": [ECOLI, YEAST, "my-genome"]}),
                      run_data, _args())
    rows = df.set_index("genome_id")
    assert rows.loc[ECOLI, "phylum"] == "Pseudomonadota"
    assert rows.loc[ECOLI, "taxonomy_source"] == "GTDB"
    assert rows.loc[YEAST, "taxonomy_source"] == "NCBI"
    assert rows.loc["my-genome", "taxonomy_source"] == "NA"


@pytest.mark.parametrize("gtdb, ncbi", [(True, False), (False, True)])
def test_with_one_taxonomy_the_summary_table_is_as_before(tables, gtdb, ncbi):
    import pandas as pd # type: ignore
    args = _args(add_gtdb_tax=gtdb, add_ncbi_tax=ncbi)
    run_data = _RunData([ECOLI])
    handler = gtdb_mod.update_mapping_dict_with_gtdb_tax_info if gtdb else \
        ncbi_mod.update_mapping_dict_with_ncbi_tax_info
    run_data = handler(args, run_data)
    df = add_tax_info(pd.DataFrame({"genome_id": [ECOLI]}), run_data, args)
    assert "taxonomy_source" not in df.columns and "source" not in df.columns
