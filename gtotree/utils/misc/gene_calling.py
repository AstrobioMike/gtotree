"""
In-process gene calling with pyrodigal, in place of the `prodigal` binary

pyrodigal is a Cython port of Prodigal 2.6.3 (same author as pyhmmer). It calls the
same genes, roughly 2-5x faster, without a subprocess or the extra pass rewriting
prodigal's output to strip its `*` stop characters.

One deliberate difference: prodigal's single-genome mode trains on at most its first
32,000,000 bases, while here training always uses the whole input. For any real
prokaryotic genome (well under 32 Mb) the two are identical; only metagenome-sized
inputs differ, and for those training on all of it is the better model anyway.
"""

import os
import warnings

# pyrodigal warns below 100 kb of training sequence, as prodigal does; the prodigal
# calls this replaced ran with -q. Set once at import (catch_warnings() per call
# isn't thread-safe, and this runs in worker threads)
warnings.filterwarnings("ignore", message=r"sequence should be at least",
                        category=UserWarning, module=r"gtotree\.utils\.misc\.gene_calling")


class GenomeTooShort(Exception):
    """Less sequence than gene calling will train on (prodigal exits 10 for this)"""


def read_contigs(path):
    """
    [(id, sequence bytes)] from a FASTA; the id is the header up to the first
    whitespace, and whitespace inside the sequence is dropped. Reads gzipped input
    directly
    """
    from gtotree.utils.misc.general import open_maybe_gzipped
    contigs = []
    header = None
    chunks = []
    with open_maybe_gzipped(path, "rb") as fh:
        for line in fh:
            if line[:1] == b">":
                if header is not None:
                    contigs.append((header, b"".join(chunks)))
                fields = line[1:].split()
                header = fields[0].decode(errors="replace") if fields else ""
                chunks = []
            elif header is not None:
                chunks.append(b"".join(line.split()))
    if header is not None:
        contigs.append((header, b"".join(chunks)))
    return contigs


def call_genes(nt_path, aa_out_path, nt_out_path=None):
    """
    Call genes on `nt_path` (prodigal's `-c` closed-ends, single mode, trained on the
    whole input) and write the proteins (no `*` stop characters) and optionally the
    CDS nucleotides, each atomically via `.part` + os.replace(). Returns the number
    of genes.

    Raises GenomeTooShort when there's too little sequence to train on.
    """
    import pyrodigal  # type: ignore

    contigs = read_contigs(nt_path)
    if not contigs:
        raise GenomeTooShort("no sequences to train gene calling on")

    finder = pyrodigal.GeneFinder(closed=True)
    try:
        # contigs are joined with prodigal's stop-codon linker for training, as
        # prodigal does, so the minimum is judged on the same length prodigal uses
        finder.train(*(seq for _, seq in contigs))
    except ValueError as err:
        if "at least" in str(err):
            raise GenomeTooShort(str(err)) from err
        raise

    outputs = [aa_out_path] + ([nt_out_path] if nt_out_path else [])
    parts = [p + ".part" for p in outputs]
    num_genes = 0
    try:
        aa_fh = open(parts[0], "w")
        nt_fh = open(parts[1], "w") if nt_out_path else None
        try:
            for contig_id, seq in contigs:
                genes = finder.find_genes(seq)
                num_genes += len(genes)
                genes.write_translations(aa_fh, sequence_id=contig_id,
                                         include_stop=False)
                if nt_fh is not None:
                    genes.write_genes(nt_fh, sequence_id=contig_id)
        finally:
            aa_fh.close()
            if nt_fh is not None:
                nt_fh.close()
        for part, final in zip(parts, outputs):
            os.replace(part, final)
    except BaseException:
        for part in parts:
            try:
                os.remove(part)
            except OSError:
                pass
        raise

    return num_genes


################################################################################
# gene finding with miniprot, for sets that ship reference proteins
################################################################################

MINIPROT = "miniprot"

# threads per miniprot call; genomes are already run `-j` at a time
MINIPROT_THREADS = 2


class GeneFindingFailed(Exception):
    """miniprot exited with an error"""


def miniprot_genes(text):
    """
    The genes in miniprot's `--trans` output (plain or `--gff`), one alignment per locus.

    Each alignment line (PAF, or `##PAF` in GFF mode, with its `AS:i:` score) is
    followed by a `##STA` line with the translated protein, and in GFF mode by its
    mRNA/CDS lines, whose CDS pieces (1-based, inclusive, stop codon included) give the
    gene's nucleotides. Reference proteins of one gene often align to different parts
    of it (e.g. different exons), so any two alignments that overlap on the same contig
    and strand are taken as one gene, and only the best-scoring one is kept; keeping
    those that overlap by less than half counted pieces of one gene as extra copies.

    Returns [(contig, start, end, strand, protein, cds_pieces)] in descending score
    order; `cds_pieces` is [(start, end)] (empty without `--gff`).
    """
    alignments, last, current = [], None, None
    for line in text.splitlines():
        if line.startswith("##STA"):
            if last is not None:
                protein = "".join(c for c in line.split("\t", 1)[1].strip().upper()
                                  if c.isalpha())
                if protein:
                    alignments.append(last + (protein, []))
                    current = alignments[-1]
            last = None
        elif line.startswith("##PAF\t") or (line and not line.startswith("#")
                                            and "\tminiprot\t" not in line):
            f = line.split("\t")
            if f[0] == "##PAF":
                f = f[1:]
            score = next((int(t[5:]) for t in f[12:] if t.startswith("AS:i:")), 0)
            last, current = (score, f[5], int(f[7]), int(f[8]), f[4]), None
        elif "\tminiprot\tCDS\t" in line and current is not None:
            f = line.split("\t")
            current[6].append((int(f[3]), int(f[4])))

    kept = []
    for score, contig, start, end, strand, protein, cds in sorted(alignments,
                                                                  key=lambda a: -a[0]):
        if any(k[0] == contig and k[3] == strand and min(k[2], end) > max(k[1], start)
               for k in kept):
            continue
        kept.append((contig, start, end, strand, protein, cds))
    return kept


_COMPLEMENT = bytes.maketrans(b"ACGTNacgtn", b"TGCANtgcan")


def cds_nucleotides(contig_seq, strand, cds_pieces):
    """A gene's CDS from its pieces (1-based, inclusive), in the gene's own direction"""
    pieces = sorted(cds_pieces)
    seq = b"".join(contig_seq[s - 1:e] for s, e in pieces)
    if strand == "-":
        seq = seq.translate(_COMPLEMENT)[::-1]
    return seq.decode().upper()


def _write_atomically(path, write):
    part = path + ".part"
    try:
        with open(part, "w") as out:
            write(out)
        os.replace(part, path)
    except BaseException:
        try:
            os.remove(part)
        except OSError:
            pass
        raise


def find_genes_with_miniprot(nt_path, ref_proteins_path, aa_out_path, nt_out_path=None,
                             threads=MINIPROT_THREADS):
    """
    Find the genes of `nt_path` by aligning `ref_proteins_path` to it with miniprot,
    and write their proteins to `aa_out_path`, and optionally their CDS nucleotides to
    `nt_out_path` under the same ids (each atomically). Returns the number found.

    Raises GeneFindingFailed if miniprot fails.
    """
    import subprocess

    try:
        result = subprocess.run([MINIPROT, "-t", str(threads), "--gff", "--trans", "-I",
                                 nt_path, ref_proteins_path],
                                check=True, capture_output=True, text=True)
    except subprocess.CalledProcessError as e:
        detail = " ".join((e.stderr or "").split())[-200:]
        raise GeneFindingFailed(f"miniprot failed: {detail}") from e

    genes = miniprot_genes(result.stdout)
    ids = [f"{g[0]}_{i}" for i, g in enumerate(genes, start=1)]

    if nt_out_path:
        contigs = dict(read_contigs(nt_path))

        def _write_nt(out):
            for gene_id, (contig, _s, _e, strand, _p, cds) in zip(ids, genes):
                out.write(f">{gene_id}\n{cds_nucleotides(contigs[contig], strand, cds)}\n")
        _write_atomically(nt_out_path, _write_nt)

    def _write_aa(out):
        for gene_id, (_c, start, end, strand, protein, _cds) in zip(ids, genes):
            out.write(f">{gene_id} {start}-{end} {strand}\n{protein}\n")
    _write_atomically(aa_out_path, _write_aa)

    return len(genes)
