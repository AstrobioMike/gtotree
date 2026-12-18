import os
import signal
import types

import pytest

from gtotree.cli import common
from gtotree import main as gtotree_main


@pytest.fixture
def restore_sigint():
    original = signal.getsignal(signal.SIGINT)
    yield
    signal.signal(signal.SIGINT, original)


def test_first_ctrl_c_raises_and_a_second_stops_at_once(restore_sigint, monkeypatch):
    common.stop_at_once_on_a_second_ctrl_c()
    handler = signal.getsignal(signal.SIGINT)

    # (caught by hand: pytest treats a KeyboardInterrupt escaping a test as the user
    # stopping the session)
    raised = False
    try:
        handler(signal.SIGINT, None)
    except KeyboardInterrupt:
        raised = True
    assert raised

    exits = []
    monkeypatch.setattr(os, "_exit", lambda code: exits.append(code))
    handler(signal.SIGINT, None)
    assert exits == [130]


def test_interrupted_before_setup_is_a_short_exit(capsys):
    with pytest.raises(SystemExit) as err:
        gtotree_main._report_interrupted(None)
    assert err.value.code == 1
    out = capsys.readouterr().out
    assert "Interrupted by user." in out and "-R" not in out


def test_interrupted_run_says_how_to_resume(capsys, monkeypatch, tmp_path):
    from gtotree.utils.misc import messaging
    from gtotree.utils.misc.context import log_file_var
    monkeypatch.setattr(messaging, "copy_log_function", lambda run_data: None)
    token = log_file_var.set(str(tmp_path / "gtotree-runlog.txt"))
    with pytest.raises(SystemExit) as err:
        gtotree_main._report_interrupted(types.SimpleNamespace())
    assert err.value.code == 1
    out = " ".join(capsys.readouterr().out.split())
    assert "rerun the same command with `-R` added" in out
    assert "Traceback" not in out
    log_file_var.reset(token)
