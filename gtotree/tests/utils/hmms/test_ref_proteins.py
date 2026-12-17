"""
Reference proteins shipped with an SCG set, and finding genes with them (miniprot)

The pair is `<name>.hmm` + `<name>-ref-proteins.faa`: a set with the file has its
genes found with miniprot, one without has them called with pyrodigal. What matters:
the file is found only beside its own HMM file, a file from another build is refused
rather than used, `gen-scg-hmms --write-ref-proteins` writes one GToTree accepts, and
miniprot's alignments become one protein per gene.
"""

import shutil
import types

import pandas as pd  # type: ignore
import pytest  # type: ignore

from gtotree.utils.hmms import ref_proteins as R
from gtotree.utils.hmms import scg_hmms_setup as S
from gtotree.utils.misc import gene_calling as G
from gtotree.utils.misc import messaging as M

needs_mmseqs = pytest.mark.skipif(shutil.which("mmseqs") is None, reason="needs MMseqs2")
needs_miniprot = pytest.mark.skipif(shutil.which("miniprot") is None, reason="needs miniprot")


def _write_ref_file(path, hmm_path, tag=True):
    md5 = R.file_md5(hmm_path)
    header = f">SCG1__g1 {R.HMM_MD5_TAG}{md5}" if tag else ">SCG1__g1"
    path.write_text(f"{header}\nMKVLA\n")


################################################################################
# finding the file beside the set
################################################################################

class TestFindRefProteins:

    def test_the_file_sits_beside_the_hmm_with_the_same_stem(self):
        assert R.ref_proteins_path_for("/sets/Fungi.hmm") == "/sets/Fungi-ref-proteins.faa"

    def test_none_when_there_is_no_file(self, tmp_path):
        hmm = tmp_path / "set.hmm"
        hmm.write_text("HMMER3/f\n")
        assert R.find_ref_proteins(str(hmm)) is None

    def test_found_when_it_names_this_hmm(self, tmp_path):
        hmm = tmp_path / "set.hmm"
        hmm.write_text("HMMER3/f\n")
        _write_ref_file(tmp_path / "set-ref-proteins.faa", hmm)
        assert R.find_ref_proteins(str(hmm)) == str(tmp_path / "set-ref-proteins.faa")

    def test_a_file_built_with_another_hmm_is_refused(self, tmp_path):
        other = tmp_path / "other.hmm"
        other.write_text("HMMER3/f other\n")
        hmm = tmp_path / "set.hmm"
        hmm.write_text("HMMER3/f\n")
        _write_ref_file(tmp_path / "set-ref-proteins.faa", other)
        with pytest.raises(R.RefProteinsMismatch, match="different HMM file"):
            R.find_ref_proteins(str(hmm))

    def test_a_file_without_the_tag_is_refused(self, tmp_path):
        hmm = tmp_path / "set.hmm"
        hmm.write_text("HMMER3/f\n")
        _write_ref_file(tmp_path / "set-ref-proteins.faa", hmm, tag=False)
        with pytest.raises(R.RefProteinsMismatch, match="doesn't look like"):
            R.find_ref_proteins(str(hmm))


################################################################################
# packaged sets: the link comes from the summary table's optional column
################################################################################

class TestPackagedRefProteins:

    def _table(self, monkeypatch, with_column=True):
        rows = {"file": ["Bacteria.hmm", "Fungi.hmm"], "target_taxa": ["bacteria", "fungi"]}
        if with_column:
            rows["ref_proteins_link"] = [float("nan"), "https://example.org/Fungi-ref-proteins.faa"]
        monkeypatch.setattr(S, "read_in_hmm_summary_table", lambda: pd.DataFrame(rows))

    def test_a_set_with_a_link_has_one(self, monkeypatch):
        self._table(monkeypatch)
        assert S.packaged_ref_proteins_url("Fungi.hmm") == \
            "https://example.org/Fungi-ref-proteins.faa"

    def test_a_set_without_one_has_none(self, monkeypatch):
        self._table(monkeypatch)
        assert S.packaged_ref_proteins_url("Bacteria.hmm") is None

    def test_a_table_without_the_column_has_none(self, monkeypatch):
        self._table(monkeypatch, with_column=False)
        assert S.packaged_ref_proteins_url("Fungi.hmm") is None

    def test_it_is_downloaded_beside_the_set_once(self, tmp_path, monkeypatch):
        self._table(monkeypatch)
        fetched = []
        monkeypatch.setattr(S, "download_with_tqdm",
                            lambda url, label, dest: fetched.append((url, dest)))
        hmm = tmp_path / "Fungi.hmm"
        S.get_packaged_ref_proteins(str(hmm), "Fungi")
        assert fetched == [("https://example.org/Fungi-ref-proteins.faa",
                            str(tmp_path / "Fungi-ref-proteins.faa"))]

        (tmp_path / "Fungi-ref-proteins.faa").write_text(">x\nM\n")
        S.get_packaged_ref_proteins(str(hmm), "Fungi")
        assert len(fetched) == 1


################################################################################
# miniprot's output -> one protein per gene
################################################################################

def _paf(score, contig, start, end, strand="+", protein="MKV"):
    cols = ["q", "100", "0", "100", strand, contig, "1000", str(start), str(end),
            "90", "300", "0", f"AS:i:{score}"]
    return "\t".join(cols) + f"\n##STA\t{protein}\n"


class TestMiniprotProteins:

    def test_overlapping_alignments_are_one_gene_kept_at_its_best(self):
        text = (_paf(100, "c1", 100, 400, protein="LOW") +
                _paf(300, "c1", 350, 900, protein="HIGH"))
        assert [g[4] for g in G.miniprot_genes(text)] == ["HIGH"]

    def test_a_slight_overlap_is_still_one_gene(self):
        """
        pieces of one gene (e.g. different exons matched by different references)
        overlap only a little; counting them apart made genes look multi-copy
        """
        text = _paf(300, "c1", 100, 1000) + _paf(200, "c1", 990, 1500)
        assert len(G.miniprot_genes(text)) == 1

    def test_other_strands_and_contigs_are_separate_genes(self):
        text = (_paf(300, "c1", 100, 400) + _paf(200, "c1", 100, 400, strand="-") +
                _paf(100, "c2", 100, 400))
        assert len(G.miniprot_genes(text)) == 3

    def test_stop_and_frameshift_characters_are_dropped(self):
        text = _paf(300, "c1", 100, 400, protein="MK*V!L")
        assert G.miniprot_genes(text)[0][4] == "MKVL"


class TestMiniprotGff:
    """`--gff` adds each alignment's CDS pieces, for nucleotide mode (`-z`)"""

    def _gff(self, score, contig, start, end, strand, protein, pieces):
        paf = _paf(score, contig, start, end, strand, protein).replace("q\t", "##PAF\tq\t", 1)
        lines = [paf.rstrip("\n"),
                 f"{contig}\tminiprot\tmRNA\t{start + 1}\t{end}\t9\t{strand}\t.\tID=MP1"]
        lines += [f"{contig}\tminiprot\tCDS\t{s}\t{e}\t9\t{strand}\t0\tParent=MP1"
                  for s, e in pieces]
        return "\n".join(lines) + "\n"

    def test_the_cds_pieces_go_with_their_alignment(self):
        text = (self._gff(300, "c1", 0, 30, "+", "MKV", [(1, 9), (16, 30)]) +
                self._gff(200, "c2", 0, 9, "+", "MK", [(1, 9)]))
        genes = G.miniprot_genes(text)
        assert [g[5] for g in genes] == [[(1, 9), (16, 30)], [(1, 9)]]

    def test_an_alignment_without_a_protein_takes_none_of_its_pieces(self):
        text = (self._gff(300, "c1", 0, 9, "+", "MKV", [(1, 9)]) +
                self._gff(200, "c2", 0, 9, "+", "*", [(1, 9)]))
        genes = G.miniprot_genes(text)
        assert len(genes) == 1 and genes[0][5] == [(1, 9)]

    def test_cds_nucleotides_join_the_pieces_in_gene_order(self):
        contig = b"ATGAAAxxxGTGTAA"
        assert G.cds_nucleotides(contig, "+", [(10, 15), (1, 6)]) == "ATGAAAGTGTAA"
        assert G.cds_nucleotides(b"TTACACxxxTTTCAT", "-", [(1, 6), (10, 15)]) == "ATGAAAGTGTAA"


@needs_miniprot
def test_miniprot_cds_nucleotides_translate_to_its_proteins(tmp_path, nt_genomes):
    from Bio.Seq import Seq  # type: ignore
    genome = nt_genomes[0]
    refs = tmp_path / "refs.faa"
    G.call_genes(str(genome), str(refs))
    aa, nt = tmp_path / "found.faa", tmp_path / "found.fasta"
    G.find_genes_with_miniprot(str(genome), str(refs), str(aa), str(nt))

    def _read(path):
        seqs, name = {}, None
        for line in path.read_text().splitlines():
            if line.startswith(">"):
                name = line[1:].split()[0]
            else:
                seqs[name] = line.strip()
        return seqs

    proteins, cds = _read(aa), _read(nt)
    assert proteins.keys() == cds.keys()
    for gene_id, protein in proteins.items():
        assert str(Seq(cds[gene_id]).translate()).rstrip("*") == protein


@needs_miniprot
def test_miniprot_finds_the_genes_its_references_came_from(tmp_path, nt_genomes):
    genome = nt_genomes[0]
    refs = tmp_path / "refs.faa"
    G.call_genes(str(genome), str(refs))
    out = tmp_path / "found.faa"
    n = G.find_genes_with_miniprot(str(genome), str(refs), str(out))
    called = [line.strip() for line in refs.read_text().splitlines()
              if not line.startswith(">")]
    found = [line.strip() for line in out.read_text().splitlines()
             if not line.startswith(">")]
    assert n == len(found) > 0
    # the mock genome's sequence is random, so its shortest called "genes" are noise;
    # every real-length one is found, within a protein miniprot may extend at its ends
    long_genes = [c for c in called if len(c) >= 50]
    assert long_genes
    assert all(any(c in f for f in found) for c in long_genes)


################################################################################
# gen-scg-hmms --write-ref-proteins
################################################################################

@needs_mmseqs
def test_written_reference_proteins_are_accepted_by_gtotree(tmp_path, nt_genomes, nt_hmm):
    from gtotree.utils.hmms.gen_scg_hmms.gen_scg_hmms_refs import write_ref_proteins

    hmm = tmp_path / "set.hmm"
    shutil.copy(nt_hmm, hmm)

    combined = tmp_path / "all-target-proteins.faa"
    with open(combined, "w") as out:
        for i, genome in enumerate(nt_genomes):
            aa = tmp_path / f"g{i}.faa"
            G.call_genes(str(genome), str(aa))
            n = 0
            for line in aa.read_text().splitlines():
                if line.startswith(">"):
                    n += 1
                    out.write(f">G{i}_{n}\n")
                else:
                    out.write(line + "\n")

    path, num = write_ref_proteins(str(hmm), str(combined), str(tmp_path), threads=2)
    assert num > 0
    assert R.find_ref_proteins(str(hmm)) == path
    headers = [line for line in open(path) if line.startswith(">")]
    assert len(headers) == num
    assert all("__G" in h for h in headers)
    # the checksum rides on the first header only
    assert R.HMM_MD5_TAG in headers[0]
    assert not any(R.HMM_MD5_TAG in h for h in headers[1:])


class TestWriteRefProteinsArgs:

    def _args(self, **kw):
        from gtotree.utils.hmms.gen_scg_hmms.gen_scg_hmms_cli import build_parser
        args = build_parser().parse_args(["-a", "GCF_000005845.2"])
        for k, v in kw.items():
            setattr(args, k, v)
        return args

    def test_it_is_off_by_default(self):
        assert self._args().write_ref_proteins is False

    def test_from_run_has_no_proteins_to_write_them_from(self, tmp_path):
        from gtotree.utils.hmms.gen_scg_hmms.gen_scg_hmms_cli import check_args
        from gtotree.utils.hmms.gen_scg_hmms.gen_scg_hmms_module import GenSCGHMMsError
        args = self._args(write_ref_proteins=True, ncbi_accessions=None,
                          from_run=str(tmp_path / "prev"),
                          output_dir=str(tmp_path / "new"))
        with pytest.raises(GenSCGHMMsError, match="--from-run"):
            check_args(args)

    def test_nucleotide_fasta_targets_are_refused(self):
        from gtotree.utils.hmms.gen_scg_hmms.gen_scg_hmms_cli import check_args
        from gtotree.utils.hmms.gen_scg_hmms.gen_scg_hmms_module import GenSCGHMMsError
        with pytest.raises(GenSCGHMMsError, match="-f"):
            check_args(self._args(write_ref_proteins=True, fasta_files=["g.fna"]))

    def test_mmseqs_is_needed(self, monkeypatch):
        from gtotree.utils.hmms.gen_scg_hmms import gen_scg_hmms_cli as C
        from gtotree.utils.hmms.gen_scg_hmms.gen_scg_hmms_module import GenSCGHMMsError
        monkeypatch.setattr(C.shutil, "which", lambda cmd: None)
        with pytest.raises(GenSCGHMMsError, match="MMseqs2"):
            C.check_args(self._args(write_ref_proteins=True))

    def test_an_all_eukaryotic_selection_is_noticed(self):
        from gtotree.utils.hmms.gen_scg_hmms.gen_scg_hmms_cli import selections_all_eukaryotic
        euk = types.SimpleNamespace(rows=[{"domain": "Eukaryota"}, {"domain": "Eukaryota"}])
        mixed = types.SimpleNamespace(rows=[{"domain": "Eukaryota"}, {"domain": "Bacteria"}])
        assert selections_all_eukaryotic([euk])
        assert not selections_all_eukaryotic([euk, mixed])
        assert not selections_all_eukaryotic([])


################################################################################
# a GToTree run with reference proteins
################################################################################

class TestGeneFindingIsChosenBySet:

    def _run_data(self, tmp_path, ref_proteins_path=""):
        return types.SimpleNamespace(
            ref_proteins_path=ref_proteins_path, nucleotide_mode=False,
            fasta_processing_dir=str(tmp_path))

    def test_a_set_with_reference_proteins_uses_miniprot(self, tmp_path, monkeypatch):
        from gtotree.utils.misc import processing_genomes as P
        used = []

        def _miniprot(nt, refs, out, nt_out=None):
            used.append(("miniprot", refs))
            open(out, "w").write(">c_1\nMKV\n")
        monkeypatch.setattr(P, "find_genes_with_miniprot", _miniprot)
        monkeypatch.setattr(P, "call_genes", lambda *a: used.append(("pyrodigal",)))

        done, error = P.run_prodigal("g", self._run_data(tmp_path, "refs.faa"),
                                     str(tmp_path / "g.fna"), "fasta")
        assert (done, error) == (True, None)
        assert used == [("miniprot", "refs.faa")]

    def test_a_set_without_them_uses_pyrodigal(self, tmp_path, monkeypatch):
        from gtotree.utils.misc import processing_genomes as P
        used = []
        monkeypatch.setattr(P, "find_genes_with_miniprot", lambda *a: used.append("miniprot"))

        def _pyrodigal(nt, out, nt_out=None):
            used.append("pyrodigal")
            open(out, "w").write(">c_1\nMKV\n")
        monkeypatch.setattr(P, "call_genes", _pyrodigal)

        P.run_prodigal("g", self._run_data(tmp_path), str(tmp_path / "g.fna"), "fasta")
        assert used == ["pyrodigal"]

    def test_a_miniprot_failure_is_that_genomes_removal_reason(self, tmp_path, monkeypatch):
        from gtotree.utils.misc import processing_genomes as P

        def _fail(*a):
            raise G.GeneFindingFailed("miniprot failed: bad input")
        monkeypatch.setattr(P, "find_genes_with_miniprot", _fail)
        done, error = P.run_prodigal("g", self._run_data(tmp_path, "refs.faa"),
                                     str(tmp_path / "g.fna"), "fasta")
        assert not done
        assert error == "miniprot failed: bad input"


class TestEukaryotesCalledWithPyrodigal:

    def _run_data(self, ref_proteins_path=""):
        genomes = [types.SimpleNamespace(id="GCF_1", prodigal_used=True),
                   types.SimpleNamespace(id="GCF_2", prodigal_used=False),
                   types.SimpleNamespace(id="GCF_3", prodigal_used=True)]
        return types.SimpleNamespace(ref_proteins_path=ref_proteins_path,
                                     eukaryotic_genome_ids=["GCF_1", "GCF_2"],
                                     ncbi_accs=genomes)

    def test_only_eukaryotes_whose_genes_were_called_count(self):
        assert M.eukaryotes_called_with_pyrodigal(self._run_data()) == ["GCF_1"]

    def test_none_count_when_the_set_ships_reference_proteins(self):
        assert M.eukaryotes_called_with_pyrodigal(self._run_data("refs.faa")) == []

    def test_one_line_for_all_of_them(self, capsys):
        M.report_eukaryotes_called_with_pyrodigal(self._run_data())
        out = capsys.readouterr().out
        assert "1 eukaryotic genome(s)" in out
        assert "may handle eukaryotic genes poorly" in out


################################################################################
# auto-picking the Fungi set
################################################################################

class TestFungiAutopick:

    @pytest.fixture(autouse=True)
    def table(self, monkeypatch):
        df = pd.DataFrame([("Bacteria.hmm", "bacteria", "domain"),
                           ("Fungi.hmm", "fungi", "kingdom"),
                           ("Universal-Hug-et-al.hmm", "bacteria,archaea,eukarya", "universal")],
                          columns=["file", "target_taxa", "rank"])
        monkeypatch.setattr(S, "read_in_hmm_summary_table", lambda: df)

    def _sel(self, *lineages):
        rows = [{"domain": d, "phylum": p} for d, p in lineages]
        return types.SimpleNamespace(canonical="X", resolved_rank="phylum", rows=rows,
                                     accessions=[])

    def test_all_fungal_selections_get_the_fungi_set(self):
        picked = S.autopick_scg_set("ncbi", [self._sel(("Eukaryota", "Ascomycota")),
                                             self._sel(("Eukaryota", "Basidiomycota"))])
        assert picked.name == "Fungi"

    def test_fungi_with_other_eukaryotes_get_the_universal_set(self):
        picked = S.autopick_scg_set("ncbi", [self._sel(("Eukaryota", "Ascomycota"),
                                                       ("Eukaryota", "Chordata"))])
        assert picked.name == S.UNIVERSAL_SCG_SET

    def test_no_packaged_fungi_set_means_the_universal_set(self, monkeypatch):
        df = pd.DataFrame([("Bacteria.hmm", "bacteria", "domain")],
                          columns=["file", "target_taxa", "rank"])
        monkeypatch.setattr(S, "read_in_hmm_summary_table", lambda: df)
        picked = S.autopick_scg_set("ncbi", [self._sel(("Eukaryota", "Ascomycota"))])
        assert picked.name == S.UNIVERSAL_SCG_SET


################################################################################
# preflight
################################################################################

class TestPreflight:

    def _args(self, **kw):
        base = dict(fasta_files=["g.fna"], genbank_files=None, ncbi_accessions=None,
                    wanted_ref_tax=None, nucleotide_mode=False, target_pfams_file=None,
                    target_kos_file=None)
        base.update(kw)
        return types.SimpleNamespace(**base)


    @pytest.mark.parametrize("flag", ["target_pfams_file", "target_kos_file"])
    def test_extra_target_searches_are_refused_with_reference_proteins(self, flag):
        from gtotree.utils.misc.preflight_checks import check_ref_protein_gene_finding
        with pytest.raises(SystemExit):
            check_ref_protein_gene_finding(self._args(**{flag: "targets.txt"}),
                                           types.SimpleNamespace(ref_proteins_path="r.faa"))

    def test_extra_target_searches_are_fine_on_proteins_alone(self, monkeypatch):
        from gtotree.utils.misc import preflight_checks as PC
        monkeypatch.setattr(PC.shutil, "which", lambda cmd: "/bin/miniprot")
        PC.check_ref_protein_gene_finding(
            self._args(fasta_files=None, target_pfams_file="targets.txt"),
            types.SimpleNamespace(ref_proteins_path="r.faa"))

    def test_miniprot_is_needed_when_genes_may_need_finding(self, monkeypatch):
        from gtotree.utils.misc import preflight_checks as PC
        monkeypatch.setattr(PC.shutil, "which", lambda cmd: None)
        with pytest.raises(SystemExit):
            PC.check_ref_protein_gene_finding(self._args(),
                                              types.SimpleNamespace(ref_proteins_path="r.faa"))

    def test_nothing_is_needed_without_reference_proteins(self, monkeypatch):
        from gtotree.utils.misc import preflight_checks as PC
        monkeypatch.setattr(PC.shutil, "which", lambda cmd: None)
        PC.check_ref_protein_gene_finding(self._args(nucleotide_mode=True),
                                          types.SimpleNamespace(ref_proteins_path=""))

    def test_amino_acid_input_alone_needs_no_miniprot(self, monkeypatch):
        from gtotree.utils.misc import preflight_checks as PC
        monkeypatch.setattr(PC.shutil, "which", lambda cmd: None)
        PC.check_ref_protein_gene_finding(self._args(fasta_files=None),
                                          types.SimpleNamespace(ref_proteins_path="r.faa"))


def test_the_w_eukaryotes_are_recorded():
    from gtotree.utils.misc.general import RunData
    from gtotree.utils.misc.preflight_checks import merge_wanted_ref_tax
    selection = types.SimpleNamespace(
        accessions=["GCF_1", "GCF_2"], canonical="Ascomycota", num_excluded=0,
        resolved_rank="phylum", effective_derep_rank="class", warnings=[],
        rows=[{"assembly_accession": "GCF_1", "domain": "Eukaryota"},
              {"assembly_accession": "GCF_2", "domain": "Bacteria"}])
    run_data = merge_wanted_ref_tax(RunData(), [selection])
    assert run_data.eukaryotic_genome_ids == ["GCF_1"]
