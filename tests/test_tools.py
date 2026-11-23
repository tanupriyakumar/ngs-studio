"""Outside programs are found on the machine, never through one person's account."""
import os
import stat

from ngsflow import manifest, tools


def _exe(path):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("#!/bin/sh\n")
    path.chmod(path.stat().st_mode | stat.S_IXUSR)
    return str(path)


def test_first_existing_location_wins(tmp_path, monkeypatch):
    monkeypatch.delenv("NGS_STUDIO_PEAR", raising=False)
    monkeypatch.setenv("PATH", str(tmp_path / "pathdir"))
    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    monkeypatch.setattr(tools, "REPO", str(tmp_path / "repo"))
    assert tools.find("pear") is None and tools.resolve({})["pear"] == "pear"
    assert [n for n, _ in tools.missing({})] == ["pear", "cutadapt"]
    on_path = _exe(tmp_path / "pathdir" / "pear")
    assert tools.find("pear") == on_path
    in_env = _exe(tmp_path / "repo" / "env" / "bin" / "pear")
    assert tools.find("pear") == in_env                                   # the tool's own environment before PATH
    listed = _exe(tmp_path / "lab" / "pear")
    assert tools.find("pear", [str(tmp_path / "gone" / "pear"), listed]) == listed   # listed locations that don't exist are skipped
    assert tools.find("pear", listed) == listed                           # one path instead of a list is fine
    chosen = _exe(tmp_path / "mine" / "pear")
    monkeypatch.setenv("NGS_STUDIO_PEAR", chosen)
    assert tools.find("pear", [listed]) == chosen
    assert [n for n, _ in tools.missing({"pear": [listed]})] == ["cutadapt"]


def test_other_entries_are_kept_and_the_shipped_manifest_has_no_home_folders():
    assert tools.resolve({"python": "/x/python"})["python"] == "/x/python"
    m = manifest.load()
    assert set(tools.PROGRAMS) <= set(m["tools"])
    text = open(os.path.join(manifest.REPO, "pipeline.yaml")).read()
    assert "/home/" not in text and "/scratch/" not in text
