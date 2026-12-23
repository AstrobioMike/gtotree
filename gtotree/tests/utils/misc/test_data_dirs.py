"""
Where the downloaded reference data lives when the conda activation script hasn't set
the location variables (containers, `conda run`, a pip install).
"""

import os

import pytest  # type: ignore

from gtotree.utils.misc import data_dirs
from gtotree.utils.misc.data_locations import ENV_VARIABLES


@pytest.fixture
def bare_env(monkeypatch, tmp_path):
    """No data variables set, a home that's ours, and an install area that isn't there"""
    for variable in list(data_dirs.DATA_SUBDIRS) + [data_dirs.UMBRELLA_VARIABLE,
                                                    "XDG_DATA_HOME"]:
        # set-then-delete so monkeypatch records the variable and undoes what
        # ensure_data_env() writes to os.environ, rather than leaking it to later tests
        monkeypatch.setenv(variable, "placeholder")
        monkeypatch.delenv(variable)
    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    monkeypatch.setattr(data_dirs, "install_data_root",
                        lambda: str(tmp_path / "install" / "share" / "gtotree"))
    monkeypatch.setattr(data_dirs, "filled_in", {})
    return tmp_path


def test_every_managed_variable_has_a_subdirectory():
    assert sorted(data_dirs.DATA_SUBDIRS) == sorted(ENV_VARIABLES)


def test_a_set_variable_is_left_alone(bare_env, monkeypatch):
    monkeypatch.setenv("GTDB_DIR", "/somewhere/gtdb/")
    monkeypatch.setenv(data_dirs.UMBRELLA_VARIABLE, str(bare_env / "umbrella"))
    assert data_dirs.resolve_data_dir("GTDB_DIR") == ("/somewhere/gtdb/",
                                                      data_dirs.ORIGIN_VARIABLE)
    data_dirs.ensure_data_env()
    assert os.environ["GTDB_DIR"] == "/somewhere/gtdb/"
    assert "GTDB_DIR" not in data_dirs.filled_in


def test_the_umbrella_variable_holds_everything_not_set(bare_env, monkeypatch):
    root = bare_env / "umbrella"
    monkeypatch.setenv(data_dirs.UMBRELLA_VARIABLE, str(root))
    data_dirs.ensure_data_env()
    for variable, subdir in data_dirs.DATA_SUBDIRS.items():
        assert os.environ[variable] == os.path.join(str(root), subdir, "")
        assert os.path.isdir(os.environ[variable])
        assert data_dirs.filled_in[variable] == data_dirs.ORIGIN_UMBRELLA


def test_a_writable_install_area_is_used_before_the_home_one(bare_env):
    installed = bare_env / "install" / "share" / "gtotree" / "hmm_sets"
    installed.mkdir(parents=True)
    path, origin = data_dirs.resolve_data_dir("GToTree_HMM_dir")
    assert (path, origin) == (os.path.join(str(installed), ""),
                              data_dirs.ORIGIN_INSTALL)


def test_a_missing_subdirectory_of_a_writable_install_area_is_still_the_install(bare_env):
    """hmm_sets/ isn't made at install time, only on first use"""
    root = bare_env / "install" / "share" / "gtotree"
    root.mkdir(parents=True)
    path, origin = data_dirs.resolve_data_dir("GToTree_HMM_dir")
    assert (path, origin) == (os.path.join(str(root), "hmm_sets", ""),
                              data_dirs.ORIGIN_INSTALL)
    data_dirs.ensure_data_env()
    assert os.path.isdir(path)


@pytest.mark.skipif(os.geteuid() == 0, reason="root can write anywhere")
def test_a_read_only_install_area_falls_back_to_the_home_one(bare_env):
    """What a Singularity image looks like: the install is there but can't be written"""
    installed = bare_env / "install" / "share" / "gtotree" / "hmm_sets"
    installed.mkdir(parents=True)
    installed.chmod(0o555)
    try:
        path, origin = data_dirs.resolve_data_dir("GToTree_HMM_dir")
    finally:
        installed.chmod(0o755)
    assert origin == data_dirs.ORIGIN_USER
    assert path == os.path.join(str(bare_env / "home"), ".local", "share", "gtotree",
                                "hmm_sets", "")


def test_xdg_data_home_is_honoured(bare_env, monkeypatch):
    monkeypatch.setenv("XDG_DATA_HOME", str(bare_env / "xdg"))
    path, origin = data_dirs.resolve_data_dir("Pfam_data_dir")
    assert origin == data_dirs.ORIGIN_USER
    assert path == os.path.join(str(bare_env / "xdg"), "gtotree", "pfam_data", "")


def test_nothing_set_ends_with_every_variable_set_and_created(bare_env):
    data_dirs.ensure_data_env()
    for variable in data_dirs.DATA_SUBDIRS:
        assert os.path.isdir(os.environ[variable])
        assert os.environ[variable].endswith(os.sep)
    assert set(data_dirs.filled_in) == set(data_dirs.DATA_SUBDIRS)


def test_an_uncreatable_location_does_not_stop_the_command(bare_env, monkeypatch,
                                                           capsys):
    """`gtotree -h` shouldn't die over a data directory; the first writer reports it"""
    blocker = bare_env / "a-file"
    blocker.write_text("")
    monkeypatch.setenv(data_dirs.UMBRELLA_VARIABLE, str(blocker))
    data_dirs.ensure_data_env()
    assert os.environ["GTDB_DIR"].startswith(str(blocker))
    # but it is said up front, once, rather than surfacing later as a failed download
    err = capsys.readouterr().err
    assert err.count("can't create its data directories") == 1
    assert str(blocker) in err and "-B " in err


def test_the_scg_set_table_ships_in_the_package_not_the_hmm_dir(bare_env, monkeypatch):
    """It was read from GToTree_HMM_dir, so relocating that directory lost it"""
    from gtotree.utils.hmms.scg_hmms_setup import (hmm_summary_table_path,
                                                   read_in_hmm_summary_table)
    monkeypatch.setenv("GToTree_HMM_dir", str(bare_env / "empty-hmm-dir"))
    assert os.path.isfile(hmm_summary_table_path())
    df = read_in_hmm_summary_table()
    assert {"file", "link"} <= set(df.columns)
    assert len(df) > 40


def test_a_copy_of_the_table_is_kept_beside_the_hmms(tmp_path):
    from gtotree.utils.hmms.scg_hmms_setup import (hmm_summary_table_path,
                                                   place_hmm_summary_table)
    packaged = open(hmm_summary_table_path()).read()
    hmm_dir = tmp_path / "hmms"
    hmm_dir.mkdir()

    shown = place_hmm_summary_table(str(hmm_dir))
    assert shown == str(hmm_dir / "hmm-sources-and-info.tsv")
    assert open(shown).read() == packaged

    # a stale copy (e.g. left by an older version) is replaced with the packaged one
    (hmm_dir / "hmm-sources-and-info.tsv").write_text("old\n")
    assert open(place_hmm_summary_table(str(hmm_dir))).read() == packaged


def test_an_unwritable_hmm_dir_points_at_the_packaged_table(tmp_path):
    from gtotree.utils.hmms.scg_hmms_setup import (hmm_summary_table_path,
                                                   place_hmm_summary_table)
    assert place_hmm_summary_table(str(tmp_path / "not-there")) == hmm_summary_table_path()
