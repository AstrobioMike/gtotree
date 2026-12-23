import sys
import traceback
from gtotree.cli.helpmenu import print_helpmenu
from gtotree.cli.parser import parser


def main(args = None):
    if args is None:
        if len(sys.argv) == 1:
            print_helpmenu()
            sys.exit()

        args = parser().parse_args()

    # data locations aren't in the environment when run without a conda activation
    # (containers, `conda run`, a pip install), so fill in any that are missing
    from gtotree.utils.misc.data_dirs import ensure_data_env
    ensure_data_env()

    # The pipeline's imports (pandas, pyarrow, pyhmmer, biopython, dendropy, ...) take
    # well over half a second, so they're only pulled in once there's a run to do.
    # `-h` and `-v` are handled by the parser above and never get here
    from gtotree.utils.misc.preflight_checks import preflight_checks
    from gtotree.utils.misc.messaging import (gtotree_header,
                                         display_initial_run_info,
                                         summarize_results,
                                         copy_log_function)
    from gtotree.main_stages.processing_genomes import process_genomes
    from gtotree.main_stages.filtering_genes import filter_genes
    from gtotree.main_stages.filtering_genomes import filter_genomes
    from gtotree.main_stages.aligning_and_preparing_SCG_sets import align_and_prepare_SCG_sets
    from gtotree.main_stages.concatenating_SCG_sets import concatenate_SCG_sets
    from gtotree.main_stages.updating_headers import update_headers
    from gtotree.main_stages.treeing import make_tree
    from gtotree.utils.misc.citations import generate_citations_info
    from gtotree.utils.misc.summary_info import generate_primary_summary_table
    from gtotree.utils.misc.itol import generate_all_search_itol_files
    from gtotree.utils.misc.general import cleanup, write_run_data
    from gtotree.utils.misc import phase_stats
    from gtotree.utils.misc.stages import PipelineStage

    from gtotree.cli.common import stop_at_once_on_a_second_ctrl_c
    stop_at_once_on_a_second_ctrl_c()

    print(gtotree_header())

    run_data = None

    # phase_stats only runs if GTT_DEBUG_TIMING=1 was set as an env var (here for testing/dev/troubleshooting)
    phase_stats.begin("preflight checks")

    try:
        args, run_data = preflight_checks(args)

        phase_stats.begin("initial run info")
        run_data = display_initial_run_info(args, run_data)

        # process_genomes opens its own per-source sub-phases
        run_data = process_genomes(args, run_data)

        phase_stats.begin("filtering genes")
        run_data = filter_genes(args, run_data)

        phase_stats.begin("filtering genomes")
        run_data = filter_genomes(args, run_data)

        phase_stats.begin("aligning and preparing SCG sets")
        run_data = align_and_prepare_SCG_sets(args, run_data)

        phase_stats.begin("concatenating SCG sets")
        run_data = concatenate_SCG_sets(run_data)

        phase_stats.begin("updating headers")
        run_data = update_headers(args, run_data)

        phase_stats.begin("treeing")
        run_data = make_tree(args, run_data)

        phase_stats.begin("summaries and citations")
        generate_citations_info(run_data)

        generate_primary_summary_table(args, run_data)

        generate_all_search_itol_files(args, run_data)

        cleanup(args, run_data)

        run_data.mark_stage_complete(PipelineStage.FINALIZE)

        write_run_data(run_data)

        summarize_results(args, run_data)

        copy_log_function(run_data)

    except KeyboardInterrupt:
        _report_interrupted(run_data)

    except Exception:
        # the run log only ever got what the reporting functions printed; an
        # unexpected crash's traceback went to the terminal alone, so nothing in the
        # output directory said why a run stopped
        _write_traceback_to_runlog()
        raise

    finally:
        phase_stats.finish()
        if run_data is not None:
            phase_stats.write_tsv(run_data.run_files_dir)
        phase_stats.report()


def _report_interrupted(run_data):
    """
    A ctrl-c ends the run with a short note rather than a traceback (which looks like
    a crash). Each stage saves what it finished, so once the output directory is set
    up, rerunning the same command with `-R` picks up from there.
    """
    from gtotree.utils.misc.messaging import report_early_exit, report_very_early_exit

    print("")
    if run_data is None:
        report_very_early_exit("Interrupted by user.", "yellow", leading_newline=False)

    message = ("Interrupted by user. To pick up where this run left off, rerun the "
               "same command with `-R` added.")
    try:
        report_early_exit(run_data, message, "yellow")
    except OSError:
        # the message is out; only the log copy failed (e.g., interrupted before its
        # directory was made)
        sys.exit(1)


def _write_traceback_to_runlog():
    from gtotree.utils.misc.context import log_file_var
    try:
        with open(log_file_var.get(), "a") as log:
            log.write("\n\nGToTree stopped on an unexpected error:\n\n")
            log.write(traceback.format_exc())
    except OSError:
        pass
