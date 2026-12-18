# Single-copy gene-sets

There are 47 single-copy gene (SCG)-set HMMs packaged with GToTree. 45 of them were
built from the [GTDB](https://gtdb.ecogenomic.org/) taxonomy (release r232), one (`Fungi`)
from NCBI's taxonomy, as described below, and one covers all 3 domains (from
[Hug et al. 2016](https://www.nature.com/articles/nmicrobiol201648)).

We can view which are available by running **`gtt hmms`**.

> **Note for GToTree v1 users:** the packaged sets changed substantially in v2. The v1
> sets are still available for download — see
> [The original (v1) SCG-sets](#the-original-v1-scg-sets) below.

## Available SCG-sets

#### Bacteria

|SCG-set|Rank|Target genes|Genomes used|Dereplicated at|
|----|:----:|:----:|:----:|:----:|
|Bacteria|domain|52|5146|family|
|Acidobacteriota|phylum|97|985|genus|
|Actinomycetota|phylum|92|1993|genus|
|Aquificota|phylum|192|114|species|
|Armatimonadota|phylum|119|201|genus|
|Babelota|phylum|107|112|genus|
|Bacillota|phylum|79|3257|genus|
|Bacillota_I|phylum|70|513|genus|
|Bacteroidota|phylum|118|2462|genus|
|Bdellovibrionota|phylum|93|245|genus|
|Campylobacterota|phylum|182|120|genus|
|Chlamydiota|phylum|117|189|genus|
|Chloroflexota|phylum|68|1061|genus|
|Cyanobacteriota|phylum|119|525|genus|
|Deinococcota|phylum|131|55|genus|
|Desulfobacterota|phylum|101|918|genus|
|Elusimicrobiota|phylum|107|112|genus|
|Fibrobacterota|phylum|113|52|genus|
|Fidelibacterota|phylum|116|89|genus|
|Fusobacteriota|phylum|129|142|species|
|Gemmatimonadota|phylum|129|267|genus|
|Myxococcota|phylum|86|129|genus|
|Myxococcota_A|phylum|83|406|genus|
|Nitrospinota|phylum|216|57|species|
|Nitrospirota|phylum|134|244|genus|
|Omnitrophota|phylum|130|366|genus|
|Patescibacteriota|phylum|53|3454|genus|
|Planctomycetota|phylum|100|1186|genus|
|Pseudomonadota|phylum|97|4932|genus|
|Spirochaetota|phylum|74|338|genus|
|Synergistota|phylum|126|62|genus|
|Thermotogota|phylum|159|117|species|
|Verrucomicrobiota|phylum|95|694|genus|
|Zixibacteria|phylum|148|107|genus|
|Alphaproteobacteria|class|106|2343|genus|
|Gammaproteobacteria|class|108|2550|genus|

#### Archaea

|SCG-set|Rank|Target genes|Genomes used|Dereplicated at|
|----|:----:|:----:|:----:|:----:|
|Archaea|domain|51|492|family|
|Asgardarchaeota|phylum|87|90|species|
|Halobacteriota|phylum|112|225|genus|
|Methanobacteriota|phylum|216|224|species|
|Micrarchaeota|phylum|76|93|genus|
|Nanobdellota|phylum|53|421|genus|
|Thermoplasmatota|phylum|93|180|genus|
|Thermoproteota|phylum|73|338|genus|

#### Eukarya

|SCG-set|Rank|Target genes|Genomes used|Dereplicated at|
|----|:----:|:----:|:----:|:----:|
|Fungi|kingdom|250|298|genus|

The `Fungi` set also comes with reference proteins, which GToTree downloads along with
it and uses to find genes in genomes that need them found (see
[The Fungi set](#the-fungi-set) below).

#### Spanning more than one domain

|SCG-set|Scope|Target genes|Source|
|----|:----:|:----:|----|
|Bacteria-and-Archaea|multi-domain|30|https://doi.org/10.1093/bioinformatics/btz188|
|Universal-Hug-et-al|universal|16|www.nature.com/articles/nmicrobiol201648|

More information on each — including the specific Pfam accessions in every set — is in the
`hmm-sources-and-info.tsv` file
[here](https://github.com/AstrobioMike/GToTree/blob/master/hmm_sets/hmm-sources-and-info.tsv),
and in the GToTree installed location (see `gtt hmms`).

## How these were generated

All sets other than the Universal Hug et al. set were built with `gtt gen-scg-hmms`, the same helper program that ships with GToTree for building your own (run `gtt gen-scg-hmms -h`). In outline:

1. All Pfams were downloaded (release 38.2 for the GTDB-based sets, 39.0 for `Fungi`).
   Those that didn't cover more than 50% (on average) of the underlying protein sequences
   that built that Pfam's HMM were filtered out, to try to limit the inclusion of multiple Pfams from the same source protein.

2. Genomes were gathered for each target taxon: from GTDB r232 for
   the bacterial and archaeal sets, and from NCBI's taxonomy for `Fungi`. 
   They were then dereplicated (to one per genus for most sets; see the
   "Dereplicated at" column above), which keeps a handful of heavily sequenced genera from
   dominating the counts.

3. The filtered Pfams were searched against all coding sequences of those genomes using
   the gathering (GA) thresholds included in the Pfam models, and hits per Pfam per genome
   were counted.

4. Only Pfams with exactly 1 hit in at least 90% of the genomes for that taxon were kept
   as that taxon's SCG-set, up to a max of 250 (`--max-hmms`, with those single-copy 
   in the most genomes being kept first). 

5. Of those, any two that hit the same protein in at least 10% of the genomes (e.g.,
   two domains of a fused, multi-functional protein) were treated as one target, and only
   the one that was single-copy in more genomes was kept. Any potential Pfam targets dropped this way are listed in the `shared-protein-exclusions.tsv` output table produced during a `gtt gen-scg-hmms` run.


### The Fungi set

`Fungi` was built with:

```bash
gtt gen-scg-hmms -w Fungi --source ncbi --ncbi-section refseq --derep-rank genus \
    --write-ref-proteins -o Fungi
```

* **Genomes:** `-w Fungi` expands to the fungal phyla in NCBI's taxonomy (NCBI places
  Fungi at kingdom, a rank the taxonomy tables don't carry). RefSeq genomes were used, so
  every one has NCBI's annotated proteins, dereplicated to one per genus within each
  phylum: 298 genomes (202 Ascomycota, 66 Basidiomycota, and 30 from 7 smaller phyla). NCBI
  has no CheckM values for eukaryotes, so there was no completeness or contamination floor.
* **Reference proteins:** for each of the 250 SCGs, each genome's best-scoring protein was
  taken, and these were clustered at 50% identity (MMseqs2), keeping one per cluster:
  14,444 proteins in all, `Fungi-ref-proteins.faa`. When a genome needs its genes found
  (nucleotide fasta, GenBank files without CDS translations, NCBI genomes without
  proteins), GToTree aligns these to it with
  [miniprot](https://github.com/lh3/miniprot) rather than calling genes with Prodigal,
  which isn't built for eukaryotic genes. In testing on six RefSeq fungi, miniprot found
  as many single-copy SCGs as NCBI's own annotated proteins did.
* **Microsporidia:** these highly reduced parasites carry far fewer of the set's genes (64
  of the 250, single-copy, in a test genome), so the default genome filter (`-G 0.5`)
  removes them from trees. Lower `-G` to keep them, with the trade-off that comes with it.
* **Mitochondria:** none of the fungal mitochondrially encoded gene families made the set,
  so the SCGs are nuclear.

A run whose `-w` genomes are all fungi selects `Fungi` automatically; with other
eukaryotes or with prokaryotes in the mix, it falls back to `Universal-Hug-et-al`.

### Building your own

`gtt gen-scg-hmms` does all of the above for any target group. The simplest form takes a
taxon directly:

```bash
gtt gen-scg-hmms -w Nitrospirota -o my-nitrospirota-scgs
```

It accepts the same genome inputs the main program does (`-a`, `-f`, `-A`, `-g`), so you
can also build a set from your own genomes. See `gtt gen-scg-hmms -h` for the filtering
options (`--min-completeness`, `--max-contamination`, `--percent-single-copy`,
`--min-pfam-coverage`, `--max-shared-protein-percent`).


For a set built from eukaryotes, the genomes come from NCBI (`--source ncbi` is used automatically 
when every `-w` target is eukaryotic); we also need to add `--write-ref-proteins`, as for `Fungi` above, e.g.:

```bash
gtt gen-scg-hmms -w Ascomycota --source ncbi --ncbi-section refseq --derep-rank genus \
    --write-ref-proteins -o my-ascomycota-scgs
```

Alongside `<name>.hmm` it writes `<name>-ref-proteins.faa`, which holds, for each SCG, the target
genomes' SCG proteins clustered at 50% identity (with MMseqs2), one seq per cluster. GToTree uses
these to find the genes in input genomes with miniprot in eukaryotes in place of a general eukaryotic gene caller (which doesn't really exist in a lightweight form). GToTree looks for the ref-proteins.faa
file beside the HMM file, so keep the two files together. Because of this process, a euk-focused HMM set
like this is built only from genomes that have proteins (i.e., annotated NCBI assemblies, GenBank files with CDS translations, amino-acid files). An input genome without already-called genes is left out rather than having its
genes called, and nucleotide fasta (`-f`) inputs aren't accepted if making a euk set. NCBI has virtually no CheckM values for
eukaryotes, so `--min-completeness` and `--max-contamination` aren't accepted as inputs when eukaryotes are involved
(which we can only see through the `-w` parameter). Using `--ncbi-section refseq` is a reasonable effort to
lean toward higher-quality genomes only.Building needs MMseqs2, which installs with GToTree.

Once a run has finished, a new set with a different `-p` and/or `--max-hmms` can be built
from it without redoing the genome downloads or the search:

```bash
gtt gen-scg-hmms --from-run my-nitrospirota-scgs -p 80 -o my-nitrospirota-scgs-p80
```

This writes a complete new output directory and leaves the original as it was. The
parameters each set was selected with are recorded in its `selection-params.tsv`.

## The original (v1) SCG-sets

The sets packaged with GToTree v1 were built in 2018 against NCBI taxonomy and Pfam 32.0.
They are no longer packaged with GToTree, but they are all still available as assets on
[this release](https://github.com/AstrobioMike/GToTree/releases/tag/original-SCG-HMMs):

Actinobacteria, Alphaproteobacteria, Archaea, Bacteria, Bacteria_and_Archaea,
Bacteroidetes, Betaproteobacteria, Chlamydiae, Cyanobacteria, Epsilonproteobacteria,
Firmicutes, Gammaproteobacteria, Proteobacteria, Tenericutes, and Universal-Hug-et-al.

To use one, download it and pass the file path to `-H`:

```bash
curl -LO https://github.com/AstrobioMike/GToTree/releases/download/original-SCG-HMMs/Firmicutes.hmm

gtotree -a accessions.txt -H Firmicutes.hmm -o my-output
```

> **Note:** `Bacteria` and `Archaea` exist in both the old and new sets, but they are not
> the same sets. The packaged v2 `-H Bacteria` has 52 target genes where v1's had 74, and
> `-H Archaea` has 51 where v1's had 76. If you are extending or reproducing an earlier
> v1 analysis, download the original set from the release above rather than relying on
> the name.
