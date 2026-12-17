"""
`gtt gen-scg-hmms --write-ref-proteins`: the reference proteins that go with a new set

For each SCG of the new set, every target genome's best-scoring protein for it is
collected, and those are clustered (MMseqs2, 50% identity over 80% coverage), keeping
one representative per cluster. The count per SCG follows how variable the gene is:
a conserved gene collapses to a few representatives, a variable one keeps more. On
six RefSeq fungi, references picked this way let miniprot find as many single-copy
SCGs as NCBI's own annotated proteins did, at about 14,000 proteins for a 250-gene
set (a fixed 50 per SCG, spread across phyla and classes, found fewer).

The file is written beside the set's HMM file (see gtotree.utils.hmms.ref_proteins),
its first header naming the HMM file's md5 so the two can't be mismatched unnoticed.
"""

import os
import shutil
import subprocess

from gtotree.utils.hmms.gen_scg_hmms.gen_scg_hmms_module import GenSCGHMMsError
from gtotree.utils.hmms.gen_scg_hmms.gen_scg_hmms_genomes import genome_id_from_protein_name
from gtotree.utils.hmms.ref_proteins import (ref_proteins_path_for, file_md5,
                                             HMM_MD5_TAG)

MMSEQS = "mmseqs"
CLUSTER_MIN_SEQ_ID = 0.5
CLUSTER_COVERAGE = 0.8

# proteins read and searched at a time, so a large build isn't held in memory at once
SEARCH_CHUNK = 200_000


def best_hits_per_genome(hmm_path, proteins_path, threads):
    """
    {scg name: {genome id: protein name}}: each genome's best-scoring protein per SCG,
    from hits passing the gathering cutoffs
    """
    import pyhmmer  # type: ignore
    from gtotree.utils.misc.general import decode_pyhmmer_text

    with pyhmmer.plan7.HMMFile(hmm_path) as fh:
        hmms = list(fh)

    best = {}
    alphabet = pyhmmer.easel.Alphabet.amino()
    with pyhmmer.easel.SequenceFile(proteins_path, digital=True, alphabet=alphabet) as sf:
        while True:
            block = sf.read_block(sequences=SEARCH_CHUNK)
            if not block:
                break
            for top in pyhmmer.hmmsearch(hmms, block, cpus=threads,
                                         bit_cutoffs="gathering"):
                scg = decode_pyhmmer_text(top.query.name)
                per_genome = best.setdefault(scg, {})
                for hit in top:
                    if not hit.included:
                        continue
                    name = decode_pyhmmer_text(hit.name)
                    genome = genome_id_from_protein_name(name)
                    if genome not in per_genome or hit.score > per_genome[genome][0]:
                        per_genome[genome] = (hit.score, name)

    return {scg: {g: name for g, (_score, name) in hits.items()}
            for scg, hits in best.items()}


def read_selected_sequences(proteins_path, wanted):
    """{protein name: sequence} for the names in `wanted`"""
    seqs = {}
    name, chunks = None, []
    with open(proteins_path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name in wanted:
                    seqs[name] = "".join(chunks)
                name, chunks = line[1:].split()[0], []
            elif name in wanted:
                chunks.append(line.strip())
    if name in wanted:
        seqs[name] = "".join(chunks)
    return seqs


def cluster_representatives(pool, work_dir, threads):
    """
    The pool's names kept as cluster representatives. A cluster holding proteins of
    more than one SCG (rare) keeps one protein of each, so no SCG loses its references
    """
    tmp = os.path.join(work_dir, "ref-protein-clustering")
    os.makedirs(tmp, exist_ok=True)
    pool_faa = os.path.join(tmp, "pool.faa")
    with open(pool_faa, "w") as out:
        for name, seq in pool.items():
            out.write(f">{name}\n{seq}\n")

    try:
        subprocess.run([MMSEQS, "easy-cluster", pool_faa, os.path.join(tmp, "clu"),
                        os.path.join(tmp, "tmp"), "--min-seq-id", str(CLUSTER_MIN_SEQ_ID),
                        "-c", str(CLUSTER_COVERAGE), "--threads", str(threads)],
                       check=True, capture_output=True, text=True)
    except subprocess.CalledProcessError as e:
        raise GenSCGHMMsError(
            f"Clustering the reference proteins with MMseqs2 failed:\n{e.stderr.strip()}"
        ) from e

    members = {}
    with open(os.path.join(tmp, "clu_cluster.tsv")) as fh:
        for line in fh:
            rep, member = line.split()
            members.setdefault(rep, []).append(member)

    shutil.rmtree(tmp, ignore_errors=True)

    kept = []
    for rep, mem in members.items():
        kept.append(rep)
        seen = {rep.split("__")[0]}
        for m in mem:
            scg = m.split("__")[0]
            if scg not in seen:
                seen.add(scg)
                kept.append(m)
    return kept


def write_ref_proteins(hmm_path, proteins_path, work_dir, threads):
    """
    Write `<name>-ref-proteins.faa` beside `hmm_path`. Returns (path, num_proteins).

    Headers are `<scg>__<genome id>`, the first also carrying `hmm_md5=<md5 of
    hmm_path>`.
    """
    best = best_hits_per_genome(hmm_path, proteins_path, threads)
    wanted = {name for hits in best.values() for name in hits.values()}
    seqs = read_selected_sequences(proteins_path, wanted)

    pool = {}
    for scg in sorted(best):
        for genome, name in sorted(best[scg].items()):
            pool[f"{scg}__{genome}"] = seqs[name]

    kept = cluster_representatives(pool, work_dir, threads)

    out_path = ref_proteins_path_for(hmm_path)
    tag = f"{HMM_MD5_TAG}{file_md5(hmm_path)}"
    part = out_path + ".part"
    with open(part, "w") as out:
        for i, name in enumerate(sorted(kept)):
            header = f"{name} {tag}" if i == 0 else name
            out.write(f">{header}\n{pool[name]}\n")
    os.replace(part, out_path)

    return out_path, len(kept)
