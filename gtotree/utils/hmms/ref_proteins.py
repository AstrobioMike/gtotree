"""
The reference proteins that can ship with an SCG-HMM set

A set built from eukaryotes (e.g. Fungi) can't have its genes called with prodigal,
which has no model of introns. Instead its genes are found by aligning reference
proteins of each SCG to the genome (miniprot). Those proteins live in a fasta beside
the set's HMM file:

    <name>.hmm
    <name>-ref-proteins.faa

The pair is the unit: a set that has the file gets its genes found with miniprot, and
a set without it gets them called with pyrodigal. `gtt gen-scg-hmms
--write-ref-proteins` writes the file, and its first record names the md5 of the HMM
file it was built with, so a reference file from another build sitting beside an HMM
file is caught rather than used.
"""

import hashlib
import os

REF_PROTEINS_SUFFIX = "-ref-proteins.faa"
HMM_MD5_TAG = "hmm_md5="


class RefProteinsMismatch(Exception):
    """A reference-protein file sits beside an HMM file it wasn't built with."""


def ref_proteins_path_for(hmm_path):
    """Where the reference proteins for `hmm_path` live, whether or not they exist"""
    base = hmm_path[:-4] if hmm_path.lower().endswith(".hmm") else hmm_path
    return base + REF_PROTEINS_SUFFIX


def file_md5(path):
    digest = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def find_ref_proteins(hmm_path):
    """
    The reference-protein file beside `hmm_path`, or None when there isn't one.

    Raises RefProteinsMismatch when the file is there but names a different HMM file
    (its first record's `hmm_md5=` tag), or holds no proteins.
    """
    path = ref_proteins_path_for(hmm_path)
    if not os.path.isfile(path):
        return None

    recorded = None
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                for field in line[1:].split():
                    if field.startswith(HMM_MD5_TAG):
                        recorded = field[len(HMM_MD5_TAG):]
                break

    name = os.path.basename(path)
    hmm_name = os.path.basename(hmm_path)
    if recorded is None:
        raise RefProteinsMismatch(
            f"'{name}' sits beside '{hmm_name}', but it doesn't look like a reference-"
            f"protein file written by `gtt gen-scg-hmms` (no `{HMM_MD5_TAG}` tag in its "
            "first header). Remove or rename it, or rebuild it with "
            "`gtt gen-scg-hmms --write-ref-proteins`.")
    if recorded != file_md5(hmm_path):
        raise RefProteinsMismatch(
            f"'{name}' sits beside '{hmm_name}', but it was built with a different HMM "
            "file, so its proteins may not match this set's genes. Keep each "
            f"`<name>.hmm` with the `<name>{REF_PROTEINS_SUFFIX}` written alongside it "
            "by the same `gtt gen-scg-hmms` run.")
    return os.path.abspath(path)
