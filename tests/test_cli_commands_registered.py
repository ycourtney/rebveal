"""Every command must actually be registered on the group.

`cli.py` ends with an `if __name__ == "__main__": main()` guard. A command
defined AFTER that guard is decorated only after `main()` has already run, so
`rebveal <cmd>` answers "No such command" while the source plainly shows it.
That happened while adding `merge`. This test names the commands so the failure
is a red test rather than a missing feature nobody notices.
"""
from rebveal.cli import main

EXPECTED = {"merge"}


def test_expected_commands_are_registered():
    registered = set(main.commands)
    assert EXPECTED <= registered, f"missing: {sorted(EXPECTED - registered)}"


def test_the_main_guard_is_the_last_statement_in_the_file():
    import ast
    import pathlib

    import rebveal.cli as m

    tree = ast.parse(pathlib.Path(m.__file__).read_text())
    last = tree.body[-1]
    assert isinstance(last, ast.If), (
        "the `if __name__` guard must be the LAST top-level statement; anything "
        "after it is defined too late to register")
