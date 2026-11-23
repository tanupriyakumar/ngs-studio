import pytest
import yaml

from ngsflow import manifest


def test_shipped_manifest_is_valid_and_ordered():
    m = manifest.load()
    assert [s["name"] for s in manifest.chain(m)] == ["prepare", "check", "merge", "count", "summary", "reports"]
    for s in m["steps"]:
        assert {"cpus", "mem", "time"} <= set(s["slurm"])
        for p in s.get("parameters") or []:
            assert p["label"]                      # every parameter has a plain-language label


def _write(tmp_path, steps):
    p = tmp_path / "pipeline.yaml"
    p.write_text(yaml.safe_dump({"manifest_version": "t", "steps": steps}))
    return str(p)


GOOD = {"name": "merge", "command": "{python} -m x {project_yaml} merge {array_index}", "per_sample": True,
        "slurm": {"cpus": 1, "mem": "1G", "time": "0:10:00"}}


def test_a_maintainer_can_add_a_step_without_touching_code(tmp_path):
    extra = {"name": "my_new_step", "command": "{python} -m mytool {project_yaml}", "slurm": {"cpus": 1, "mem": "1G", "time": "0:05:00"},
             "parameters": [{"key": "k", "type": "int", "default": 1, "label": "A number"}]}
    m = manifest.load(_write(tmp_path, [GOOD, extra]))
    assert [s["name"] for s in manifest.chain(m)] == ["merge", "my_new_step"]


@pytest.mark.parametrize("change, message", [
    ({"slurm": {"cpus": 1, "mem": "1G"}}, "slurm.time is required"),
    ({"slurm": {"cpus": 1, "mem": "1G", "time": "ten minutes"}}, "slurm.time must look like"),
    ({"command": "{python} {nonsense}"}, "unknown placeholder"),
    ({"command": "{python} -m x {project_yaml}"}, "needs {array_index}"),
    ({"name": "Bad Name"}, "lower-case"),
    ({"parameters": [{"key": "k", "type": "int"}]}, "plain-language 'label'"),
    ({"parameters": [{"key": "k", "type": "mystery", "label": "K"}]}, "unknown type"),
])
def test_mistakes_are_reported_in_words(tmp_path, change, message):
    with pytest.raises(manifest.ManifestError) as e:
        manifest.load(_write(tmp_path, [dict(GOOD, **change)]))
    assert message in str(e.value)


def test_duplicate_step_names_are_refused(tmp_path):
    with pytest.raises(manifest.ManifestError) as e:
        manifest.load(_write(tmp_path, [GOOD, GOOD]))
    assert "duplicate" in str(e.value)
