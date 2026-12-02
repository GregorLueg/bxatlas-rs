import bxatlas


def test_version_is_exposed() -> None:
    assert isinstance(bxatlas.__version__, str)
