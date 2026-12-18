"""
Driver-side --wanted-ref-tax (-w) resolution
"""

from gtotree.utils.taxonomy.tax_derep import select_ref_genomes, size_advice
from gtotree.utils.taxonomy.empty_selection import empty_selection_message
from gtotree.utils.taxonomy.tax_targets import (expand_all_targets, is_all_target,
                                                is_expanded_target, group_target,
                                                group_phyla_in_asset, domains_in_asset)
from gtotree.utils.taxonomy.tax_select import (resolve_taxon, find_ranks_for_taxon,
                                               TaxonNotFound, AmbiguousTaxon,
                                               CrossDomainTaxon)
from gtotree.utils.taxonomy.tax_ranks import normalize_taxon_name
from gtotree.utils.gtdb.get_gtdb_data import (gtdb_data_table_path,
                                              check_gtdb_location_var_is_set,
                                              report_gtdb_version_info)
from gtotree.utils.ncbi.get_ncbi_assembly_data import (ncbi_data_table_path,
                                                       check_ncbi_assembly_info_location_var_is_set,
                                                       read_date_retrieved)


_SOURCE_ASSETS = {
    "gtdb": ("gtdb", gtdb_data_table_path),
    "ncbi": ("ncbi", ncbi_data_table_path),
}


NCBI_SECTION_PREFIXES = {
    "refseq": ("GCF_",),
    "genbank": ("GCA_",),
    "both": None,
}


GTDB_SECTIONS = {
    "reps": True,
    "all": False,
}

DEFAULT_GTDB_SECTION = "reps"

#: how each --gtdb-section reads in the `-w` source header
GTDB_SECTION_LABELS = {
    "reps": "species representatives",
    "all": "all genomes",
}


def section_prefixes(source, ncbi_section):
    """
    Accession prefixes for an --ncbi-section value, or None for no restriction.
    """
    if str(source).strip().lower() == "gtdb":
        return None
    return NCBI_SECTION_PREFIXES.get(str(ncbi_section or "refseq").strip().lower())


def resolved_gtdb_section(gtdb_section):
    """
    The effective --gtdb-section, filling the default in for an unset flag.

    The flag is declared with `default=None` rather than `default="reps"` so that
    "the user typed this" stays distinguishable from "the user got the default".
    The empty-selection messaging needs that distinction to decide whether it may
    blame a flag. Everything that wants the VALUE goes through here.
    """
    value = str(gtdb_section or DEFAULT_GTDB_SECTION).strip().lower()
    return value if value in GTDB_SECTIONS else DEFAULT_GTDB_SECTION


def reps_only_for(source, gtdb_section):
    """
    The `reps_only` a driver's --source/--gtdb-section pair asks for.

    Returns None under `--source ncbi`, which defers to NCBI's own default (all
    genomes) exactly as before. `--gtdb-section` is inert there, the same way
    `--ncbi-section` is inert under GTDB.
    """
    if str(source).strip().lower() != "gtdb":
        return None
    return GTDB_SECTIONS[resolved_gtdb_section(gtdb_section)]


def describe_gtdb_section(source, gtdb_section):
    """
    The pool half of the `-w` source header ('species representatives'), or None.
    """
    if str(source).strip().lower() != "gtdb":
        return None
    return GTDB_SECTION_LABELS[resolved_gtdb_section(gtdb_section)]


class WantedRefTaxError(Exception):
    """A --wanted-ref-tax request that resolved to nothing usable."""


def _table_path_for_source(source):
    """The asset path for a driver `--source` value. Raises WantedRefTaxError."""
    key = str(source).strip().lower()
    if key not in _SOURCE_ASSETS:
        raise WantedRefTaxError(
            f"'{source}' is not a recognized --source for --wanted-ref-tax "
            f"(expected one of: {', '.join(s.upper() for s in _SOURCE_ASSETS)}).")
    core_source, table_path_fn = _SOURCE_ASSETS[key]
    return core_source, table_path_fn()


def expand_wanted_ref_tax(source, taxa, ncbi_section=None, assembly_levels=None):
    """
    Expand 'all' and group names (e.g. 'Fungi', see tax_targets.GROUP_TARGETS) in
    `taxa`, preserving order and dropping duplicates.

    A group expands only to its phyla that have genomes in the pool `ncbi_section` and
    `assembly_levels` leave, the same pool the pull itself uses.

    Returns (expanded_taxa, notes, optional): `notes` holds one line per expansion for
    the caller to print (empty when nothing was expanded), and `optional` the
    lowercased names that came only from a group. A group's phylum can select nothing
    (e.g., NCBI assigns no class to any Microsporidia, so dereplicating by class leaves
    none), and such a phylum falls back to its single best genome (`within_group`)
    rather than stopping the run; a taxon named on its own still stops it.

    Raises WantedRefTaxError for an unknown source, a group under GTDB (which holds
    only Bacteria and Archaea), or a group with no genomes in the pool.
    """
    taxa = [t for t in (taxa or []) if str(t).strip()]
    if not any(is_expanded_target(t) for t in taxa):
        return taxa, [], set()

    core_source, table_path = _table_path_for_source(source)
    source_label = str(source).upper()
    notes = []

    if any(is_all_target(t) for t in taxa):
        taxa, domains = expand_all_targets(table_path, core_source, taxa)
        notes.append(f"`-w all` was expanded to the domains in the {source_label} "
                     f"table: {', '.join(domains)}.")

    expanded = []
    seen = set()
    named = {str(t).strip().lower() for t in taxa if group_target(t) is None}
    optional = set()
    for taxon in taxa:
        group = group_target(taxon)
        if group is None:
            names = [taxon]
        else:
            if core_source == "gtdb":
                raise WantedRefTaxError(
                    f"`-w {group.name}` needs `--source ncbi`, since GTDB holds only "
                    "bacteria and archaea.")
            names = group_phyla_in_asset(
                table_path, core_source, group,
                accession_prefixes=section_prefixes(source, ncbi_section),
                assembly_levels=assembly_levels)
            if not names:
                raise WantedRefTaxError(
                    f"None of the {group.name} phyla have genomes in the "
                    f"{source_label} table with the settings given (e.g., "
                    f"`--ncbi-section {ncbi_section or 'refseq'}`).")
            notes.append(f"`-w {group.name}` was expanded to its {len(names)} phyla "
                         f"with genomes in the {source_label} table: "
                         f"{', '.join(names)}.")
            optional |= {n.lower() for n in names} - named
        for name in names:
            key = str(name).strip().lower()
            if key not in seen:
                seen.add(key)
                expanded.append(name)

    return expanded, notes, optional


EUKARYOTIC_DOMAIN = "Eukaryota"


def eukaryotic_targets(source, taxa, target_rank=None, target_domain=None):
    """
    The `-w` targets in `taxa` (as given, before expansion) that select eukaryotes:
    a eukaryotic group (e.g. 'Fungi'), 'all' when the table holds eukaryotes, or a
    taxon whose domain is Eukaryota.

    Only reads the taxonomy table, so it's cheap enough to run before any selection.
    A taxon that doesn't resolve cleanly (not found, ambiguous, in more than one
    domain) is skipped here; the selection that follows reports it properly.
    """
    core_source, table_path = _table_path_for_source(source)
    if core_source == "gtdb":
        return []   # GTDB holds only bacteria and archaea

    found = []
    for taxon in taxa or []:
        if not str(taxon).strip():
            continue
        group = group_target(taxon)
        if group is not None:
            if group.domain == EUKARYOTIC_DOMAIN:
                found.append(group.name)
            continue
        if is_all_target(taxon):
            if EUKARYOTIC_DOMAIN in domains_in_asset(table_path, core_source):
                found.append(str(taxon).strip())
            continue
        try:
            canonical, _rank, domain = resolve_taxon(table_path, taxon, target_rank,
                                                     target_domain)
        except (TaxonNotFound, AmbiguousTaxon, CrossDomainTaxon, ValueError):
            continue
        if domain == EUKARYOTIC_DOMAIN:
            found.append(canonical)
    return found


def check_quality_floor_targets(source, taxa, min_completeness=None,
                                max_contamination=None, target_rank=None,
                                target_domain=None):
    """
    Stop before selection when a checkm floor is set and `-w` reaches eukaryotes.

    NCBI records checkm values for virtually no eukaryotes (1 of 74,328 in the Nov 2026
    table), so the floor would remove essentially every eukaryotic genome: leaving
    nothing (reported as if the floor were just too strict), or dropping them quietly
    alongside prokaryotes that do have values.

    Raises WantedRefTaxError naming the eukaryotic targets.
    """
    if min_completeness is None and max_contamination is None:
        return
    euks = eukaryotic_targets(source, taxa, target_rank=target_rank,
                              target_domain=target_domain)
    if not euks:
        return

    flags = []
    if min_completeness is not None:
        flags.append("`--min-completeness`")
    if max_contamination is not None:
        flags.append("`--max-contamination`")
    flag_text = " and ".join(flags)
    names = ", ".join(f"'{name}'" for name in euks)
    which = "it selects" if len(euks) == 1 else "they select"
    raise WantedRefTaxError(
        f"NCBI records checkm values for virtually no eukaryotes, so {flag_text} "
        f"can't be applied to the `-w` target{'s' if len(euks) > 1 else ''} {names} "
        f"(nearly every eukaryotic genome {which} would be removed). Leave "
        f"{'it' if len(flags) == 1 else 'them'} off for eukaryotes; "
        "`--ncbi-section refseq` is the usual stand-in for quality.")


#: what `--source` means when it isn't given and `-w` doesn't call for NCBI
DEFAULT_SOURCE = "gtdb"


def _gtdb_table():
    """The GTDB table's path, fetched first if it isn't here yet"""
    from gtotree.utils.gtdb.get_gtdb_data import get_gtdb_data
    get_gtdb_data()
    return gtdb_data_table_path()


def _ncbi_table():
    """The NCBI table's path, fetched first if it isn't here yet"""
    from gtotree.utils.ncbi.get_ncbi_assembly_data import get_ncbi_assembly_data
    get_ncbi_assembly_data()
    return ncbi_data_table_path()


def _taxon_home(taxon, target_domain=None):
    """
    Where a `-w` target lives, for choosing the source: "gtdb" (in GTDB's taxonomy, or
    'all'), "eukaryote" (a eukaryotic group, or a name NCBI has only as eukaryotic),
    "ncbi" (a prokaryotic name NCBI has and GTDB doesn't), or None (in neither, or a
    taxid; the selection reports it)

    GTDB is checked first, so a name in both stays on GTDB. NCBI's table is only read
    for a name GTDB doesn't have.
    """
    if is_all_target(taxon):
        return "gtdb"
    group = group_target(taxon)
    if group is not None:
        return "eukaryote" if group.domain == EUKARYOTIC_DOMAIN else "ncbi"
    if str(taxon).strip().isdigit():
        return None

    wants_eukaryote = (target_domain is not None and
                       normalize_taxon_name(target_domain).lower()
                       == EUKARYOTIC_DOMAIN.lower())
    if not wants_eukaryote:
        try:
            find_ranks_for_taxon(_gtdb_table(), taxon)
            return "gtdb"
        except TaxonNotFound:
            pass

    try:
        _canonical, _ranks, domains = find_ranks_for_taxon(_ncbi_table(), taxon)
    except TaxonNotFound:
        return None
    if EUKARYOTIC_DOMAIN in domains and (wants_eukaryote or len(domains) == 1):
        return "eukaryote"
    return "ncbi" if domains else None


def choose_source(source, taxa, target_domain=None, gtdb_section=None):
    """
    Settle `--source` for a run's `-w` targets.

    `source` is what was given, or None when `--source` wasn't. When it wasn't and
    every `-w` target is eukaryotic (GTDB holds only bacteria and archaea), the source
    becomes NCBI, with a note saying so; otherwise it's DEFAULT_SOURCE. A run that
    can't be settled stops with a message: an explicit `--source gtdb` (or
    `--gtdb-section`) with eukaryotic targets, eukaryotes mixed with GTDB targets
    (switching would change how the prokaryotes are picked), or a prokaryotic name
    only NCBI has.

    Returns (source, note); note is None unless the source was switched.
    Raises WantedRefTaxError.
    """
    given = str(source).strip().lower() if source is not None else None
    taxa = [t for t in (taxa or []) if str(t).strip()]
    if given == "ncbi" or not taxa:
        return given or DEFAULT_SOURCE, None

    homes = [(str(t).strip(), _taxon_home(t, target_domain)) for t in taxa]
    euks = [t for t, home in homes if home == "eukaryote"]
    in_gtdb = [t for t, home in homes if home == "gtdb"]
    ncbi_only = [t for t, home in homes if home == "ncbi"]

    def quoted(names):
        return ", ".join(f"'{n}'" for n in names)

    def plural(names, one, many):
        return one if len(names) == 1 else many

    if euks:
        if given == "gtdb":
            raise WantedRefTaxError(
                f"The `-w` {plural(euks, 'target', 'targets')} {quoted(euks)} "
                f"{plural(euks, 'is', 'are')} eukaryotic, and GTDB holds only bacteria "
                f"and archaea, so `--source gtdb` can't be used with "
                f"{plural(euks, 'it', 'them')}. Use `--source ncbi` instead.")
        if gtdb_section is not None:
            raise WantedRefTaxError(
                f"The `-w` {plural(euks, 'target', 'targets')} {quoted(euks)} "
                f"{plural(euks, 'is', 'are')} eukaryotic, so {plural(euks, 'it', 'they')} "
                "can only come from NCBI, and `--gtdb-section` applies only to GTDB. "
                "Drop `--gtdb-section`.")
        if in_gtdb:
            from_ncbi = euks + ncbi_only
            raise WantedRefTaxError(
                f"The `-w` {plural(euks, 'target', 'targets')} {quoted(euks)} "
                f"{plural(euks, 'is', 'are')} eukaryotic, which only NCBI's taxonomy "
                f"holds, while {quoted(in_gtdb)} would come from GTDB. To keep GTDB's "
                f"taxonomy for {quoted(in_gtdb)}, get {plural(in_gtdb, 'its', 'their')} "
                "accessions with `gtt get-accs-from-gtdb` and those for "
                f"{quoted(from_ncbi)} with `gtt get-accs-from-ncbi`, then give the "
                "combined list to `-a` in place of `-w` (in a GToTree run, `-D` and "
                "`-t` together then label each genome with its own taxonomy). Or, to "
                "take them all from "
                "NCBI, add `--source ncbi` (the prokaryotes are then selected from "
                "NCBI's taxonomy and genomes too).")
        if ncbi_only:
            not_in = "isn't" if len(ncbi_only) == 1 else "aren't"
            raise WantedRefTaxError(
                f"The `-w` {plural(euks, 'target', 'targets')} {quoted(euks)} "
                f"{plural(euks, 'is', 'are')} eukaryotic, and {quoted(ncbi_only)} "
                f"{not_in} in GTDB's taxonomy; all are in NCBI's. To select them "
                "from NCBI, add `--source ncbi`.")
        return "ncbi", (
            f"GTDB holds only bacteria and archaea, so `-w` "
            f"{quoted(euks)} {plural(euks, 'is', 'are')} being taken from NCBI (as "
            "with `--source ncbi`).")

    if ncbi_only:
        raise WantedRefTaxError(
            f"The `-w` {plural(ncbi_only, 'taxon', 'taxa')} {quoted(ncbi_only)} "
            f"{plural(ncbi_only, 'is', 'are')}n't in GTDB's taxonomy, but "
            f"{plural(ncbi_only, 'is', 'are')} in NCBI's. To select from NCBI, add "
            "`--source ncbi`.")

    return given or DEFAULT_SOURCE, None


def settle_source(args):
    """
    choose_source() for a parsed `args`, setting `args.source` and recording any note
    on `args.source_note` for the start-of-run reporting. Raises WantedRefTaxError.
    """
    wanted = getattr(args, "wanted_ref_tax", None)
    if isinstance(wanted, str):
        wanted = [wanted]
    args.source, args.source_note = choose_source(
        getattr(args, "source", None), wanted,
        target_domain=getattr(args, "target_domain", None),
        gtdb_section=getattr(args, "gtdb_section", None))
    return args


def describe_source_version(source):
    try:
        if source == "gtdb":
            location = check_gtdb_location_var_is_set()
            version, release_date = report_gtdb_version_info(location)
            if release_date:
                return f"GTDB {version} (released {release_date})"
            return f"GTDB {version}"
        if source == "ncbi":
            location = check_ncbi_assembly_info_location_var_is_set()
            accessed = read_date_retrieved(location)
            return f"NCBI (accessed {accessed})"
    except (OSError, ValueError, IndexError, SystemExit):
        return None
    return None


def resolve_wanted_ref_tax_accessions(source, taxon, target_rank=None,
                                      derep_rank="auto", min_completeness=None,
                                      max_contamination=None, target_domain=None,
                                      ncbi_section="refseq", include_rows=True,
                                      building_tree=False, exclude_cores=None,
                                      reps_only=None, assembly_levels=None,
                                      reps_only_requested=None, reps_flag=None,
                                      reps_widen_hint=None, within_group=False):
    """
    Resolve `-w <taxon>` to a list of assembly accessions plus the RefGenomeSelection
    it came from (for warnings / provenance the caller may want to surface).

    Parameters
    ----------
    source : str
        The driver's --source value ('gtdb' or 'ncbi'; case-insensitive here).
    taxon : str
        The -w taxon name.
    target_rank : str or None
        --target-rank; disambiguates a name that lives at multiple ranks.
    derep_rank : str
        --derep-rank ('auto' | 'off' | a rank name).
    min_completeness : float or None
        --min-completeness; drops candidates below this checkm completeness before
        selection. None (the default) means no floor.
    max_contamination : float or None
        --max-contamination; drops candidates above this checkm contamination before
        selection. None (the default) means no ceiling.
    ncbi_section : str
        --ncbi-section ('refseq' | 'genbank' | 'both')
    target_domain : str or None
        --target-domain; disambiguates a name shared across domains (e.g. `Bacillus`).
        Without it such a name raises CrossDomainTaxon. Also scopes selection to that
        domain and drives the domain-aware `auto` derep step.
    include_rows : bool
        Whether to carry the selected genomes' metadata rows back on the returned
        selection. Default True, and the main driver needs them -- scg_hmms_setup
        reads the pulled rows' lineage to auto-select an HMM set. Pass False only from
        a caller that wants accessions and counts alone (`gtt dl-ncbi-assemblies`); it
        skips a second filtered read of the asset per taxon without changing which
        genomes are selected.
    reps_only : bool or None
        Restrict the candidate pool to the source's representative/reference
        genomes. None (the default) defers to the source's own default, which is
        representatives-only for GTDB and all genomes for NCBI. Callers that want
        the same meaning for both sources pass an explicit bool.
    assembly_levels : list or None
        Optional assembly_level restriction, applied to the candidate pool before
        selection.
    reps_only_requested : bool or None
        Whether the USER asked for a representatives-only pool, as opposed to
        inheriting it from a source default or a flag default. Only the
        empty-selection messaging reads it, to decide whether it may blame a flag.
        None (the default) means "same as `reps_only`", which is right for a surface
        whose reps-only pool only ever comes from an explicit flag. A surface whose
        DEFAULT is reps-only (the `-w` drivers, via `--gtdb-section`) must pass this
        explicitly, or an empty result will accuse the user of a flag they never
        typed.
    reps_flag : str or None
        How this surface spells the flag that narrows to representatives, for the
        empty-selection message. Defaults to `--representatives-only`.
    reps_widen_hint : str or None
        How this surface spells widening the pool back out (e.g. `--gtdb-section
        all`), for the empty-selection message. None where there is no such flag.
    exclude_cores : set or None
        Accession cores from `--exclusion-list`. Handed to the selection core rather
        than applied to its result, so the listed genomes leave the candidate pool
        before dereplication: excluding a group's chosen representative promotes the
        next-best genome in that group instead of dropping the group entirely.
    within_group : bool
        The taxon is one of a group's phyla (see expand_wanted_ref_tax), where one
        phylum selecting nothing shouldn't stop the run. If dereplication leaves
        nothing (e.g., no genome has a class assigned), its single best genome is kept
        instead; if even that finds nothing, an empty selection comes back with the
        reason as a warning, instead of raising.
    building_tree : bool
        Whether the selected genomes become a tree. Only the main GToTree driver sets
        this; `gtt gen-scg-hmms` and `gtt search-annotations` share this
        entry point but use the genomes as a search set, so tree-framed advice ("that
        is a very large tree", "consider a coarser --derep-rank") is wrong for them.

    Returns
    -------
    (accessions, selection) : (list[str], RefGenomeSelection)

    Raises
    ------
    WantedRefTaxError
        Unknown source, or the selection produced no accessions.
    TaxonNotFound, AmbiguousTaxon, CrossDomainTaxon, ValueError
        Propagated from the taxonomy core for the CLI layer to translate.
    """

    core_source, table_path = _table_path_for_source(source)

    # liveness screening: ensuring what we pick from gtdb is still present in ncbi (e.g., not suppressed)
    screen_against = ncbi_data_table_path() if core_source == "gtdb" else None

    selection = select_ref_genomes(
        table_path, core_source, taxon,
        target_rank=target_rank, derep_rank=derep_rank,
        screen_against=screen_against,
        accession_prefixes=section_prefixes(source, ncbi_section),
        reps_only=reps_only,
        assembly_levels=assembly_levels,
        min_completeness=min_completeness,
        max_contamination=max_contamination,
        target_domain=target_domain,
        exclude_cores=exclude_cores,
        include_rows=include_rows,
        diagnose_empty=True)

    if not selection.accessions:
        message = empty_selection_message(
            selection, taxon_flag="--wanted-ref-tax",
            assembly_levels=assembly_levels,
            ncbi_section=(None if str(source).strip().lower() == "gtdb"
                          else ncbi_section),
            reps_only_requested=(bool(reps_only) if reps_only_requested is None
                                 else bool(reps_only_requested)),
            reps_flag=reps_flag,
            reps_widen_hint=reps_widen_hint,
            min_completeness=min_completeness,
            max_contamination=max_contamination)
        if not within_group:
            raise WantedRefTaxError(message)

        derep = selection.effective_derep_rank
        if derep and derep != selection.resolved_rank:
            fallback = select_ref_genomes(
                table_path, core_source, selection.canonical,
                target_rank=selection.resolved_rank,
                derep_rank=selection.resolved_rank,
                screen_against=screen_against,
                accession_prefixes=section_prefixes(source, ncbi_section),
                reps_only=reps_only,
                assembly_levels=assembly_levels,
                min_completeness=min_completeness,
                max_contamination=max_contamination,
                target_domain=target_domain,
                exclude_cores=exclude_cores,
                include_rows=include_rows)
            if fallback.accessions:
                # the fallback's own warning is the generic "same rank as the target"
                # one, which would read as though the user had asked for it
                fallback.warnings = [
                    f"No '{selection.canonical}' genome had a {derep} assigned, so its "
                    f"single best genome was kept instead of one per {derep}."]
                return fallback.accessions, fallback

        selection.warnings.append(f"'{taxon}' was left out: {message}")
        return [], selection

    # a group's phyla are one request: per-phylum "only N genomes" advice would be
    # repeated for each and misread as the whole selection's size
    if building_tree and not within_group:
        selection.warnings.extend(
            size_advice(len(selection.accessions),
                        selection.resolved_rank,
                        selection.effective_derep_rank))

    return selection.accessions, selection
