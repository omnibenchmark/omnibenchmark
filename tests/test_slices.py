import io
import os
import shutil
import json
import tarfile
from pathlib import Path
from types import SimpleNamespace as NS

import pytest

from omnibenchmark.slices import (
    NODES_FILE,
    pack,
    select,
    slice_hash,
    slice_label,
    use_snapshots,
)


def _meta():
    def n(id, stage, parents, key=None):
        return dict(
            id=id, stage=stage, dir=f"x/{stage}.{id}", key=key or id, parents=parents
        )

    return {
        "stages": ["fetch", "data", "method", "summary"],
        "nodes": [
            n("f", "fetch", []),
            n("d1", "data", ["f"]),
            n("d2", "data", ["f"]),
            n("m1", "method", ["d1"]),
            n("m2", "method", ["d2"]),
            n("s", "summary", ["m1", "m2"]),
        ],
    }


def _ids(nodes):
    return sorted(n["id"] for n in nodes)


@pytest.mark.short
def test_select_is_ancestor_closed():
    meta = _meta()
    assert _ids(select(meta, "data")) == ["d1", "d2", "f"]
    # the trunk comes along; the gather over both groups is in neither
    assert _ids(select(meta, None, "d1")) == ["d1", "f", "m1"]
    assert _ids(select(meta, "data", "d1")) == ["d1", "f"]
    # a cut below the root's stage holds nothing of its group
    assert select(meta, "fetch", "d1") == []
    assert len(select(meta)) == 6
    d1 = meta["nodes"][1]
    assert slice_label("method", d1) == "data.d1.until-method"
    assert slice_label(None, None) == "all"


@pytest.mark.short
def test_slice_hash_follows_keys_not_order():
    meta = _meta()
    cut = slice_hash(select(meta, "data"))
    meta["nodes"].reverse()
    assert slice_hash(select(meta, "data")) == cut
    meta["nodes"][0]["key"] = "changed"  # the summary node: outside the cut
    assert slice_hash(select(meta, "data")) == cut
    next(n for n in meta["nodes"] if n["id"] == "f")["key"] = "changed"
    assert slice_hash(select(meta, "data")) != cut


def _tar(path, members: dict):
    with tarfile.open(path, "w:gz") as tar:
        for name, text in members.items():
            info = tarfile.TarInfo(name)
            info.size = len(text)
            tar.addfile(info, io.BytesIO(text.encode()))


@pytest.mark.short
def test_use_snapshots_checks_each_node_key(tmp_path):
    """A file named by the right slice hash is used only if every node in it
    carries the key this plan computes."""
    meta = {
        "stages": ["data"],
        "nodes": [
            dict(id="d1", stage="data", dir="data.d1", key="k1", parents=[]),
            dict(id="d2", stage="data", dir="data.d2", key="k2", parents=[]),
        ],
    }
    out, store = tmp_path / "out", tmp_path / "store"
    (out / NODES_FILE).parent.mkdir(parents=True)
    (out / NODES_FILE).write_text(json.dumps(meta))
    store.mkdir()
    name = f"b-1-00000000-all_{slice_hash(meta['nodes'])}.tar.gz"
    good = {"data.d1/.key": "k1\n", "data.d1/x": "1", "data.d2/.key": "k2\n"}

    _tar(store / name, {**good, "data.d2/.key": "other\n"})
    (line,) = use_snapshots(out, store)
    assert line.startswith("skipped") and "data.d2" in line
    assert not (out / "data.d1").exists()

    _tar(store / name, {k: v for k, v in good.items() if k != "data.d2/.key"})
    assert use_snapshots(out, store)[0].startswith("skipped")

    _tar(store / name, good)
    assert use_snapshots(out, store) == [f"extracted {name}: 2 nodes"]
    assert (out / "data.d1" / "x").read_text() == "1"


@pytest.mark.short
def test_pack_refuses_what_is_not_a_result(tmp_path):
    out = tmp_path / "out"
    node = dict(id="d1", stage="data", dir="data.d1", key="k1", parents=[])
    node["outputs"] = ["data.d1/x"]
    meta = dict(benchmark="b", version="1", plan_hash="0" * 64, stages=["data"])

    def write(**changes):
        (out / NODES_FILE).parent.mkdir(parents=True, exist_ok=True)
        (out / NODES_FILE).write_text(json.dumps({**meta, "nodes": [node | changes]}))

    (out / "data.d1").mkdir(parents=True)
    (out / "data.d1" / "x").write_text("")
    (out / "data.d1" / ".key").write_text("k1\n")
    write()
    assert pack(out, tmp_path / "a")[0].startswith("created")

    # the rule of a failed node exits 0 under -k and leaves empty outputs
    (out / "data.d1" / "failure.json").write_text("{}")
    with pytest.raises(ValueError, match="failed"):
        pack(out, tmp_path / "b")
    (out / "data.d1" / "failure.json").unlink()

    write(keyed=False)
    with pytest.raises(ValueError, match="cannot be in a snapshot"):
        pack(out, tmp_path / "c")
    write(key="other")
    with pytest.raises(ValueError, match="as it resolves now"):
        pack(out, tmp_path / "d")


def _node(id, parents=(), commit="c1", dirty=False, env=None, params=None):
    module = NS(
        repository_url="https://x/m",
        commit=commit,
        dirty=dirty,
        entrypoint="run.py",
        resolved_environment=env,
    )
    return NS(
        id=id,
        stage_id="data" if not parents else "method",
        module=module,
        parameters=params,
        node_dir=f"x/{id}",
        outputs={"o": f"x/{id}/o"},
        parents=list(parents),
        gathered_from=[],
        parent_id=None,
    )


@pytest.mark.short
def test_node_keys_commit_to_the_upstream_cone(tmp_path):
    from omnibenchmark.slices import node_keys, write_nodes

    (tmp_path / "env.yml").write_text("deps: [a]")
    conda = NS(reference="env.yml", backend_type="conda")
    image = NS(reference="img.sif", backend_type="apptainer")
    nodes = [_node("d", env=conda), _node("m", ["d"], env=image)]
    keys = node_keys(nodes, tmp_path)
    assert node_keys(nodes, tmp_path) == keys

    # a change upstream changes every key below it
    (tmp_path / "env.yml").write_text("deps: [b]")
    changed = node_keys(nodes, tmp_path)
    assert changed["d"] != keys["d"] and changed["m"] != keys["m"]
    nodes[1].module.commit = "c2"
    assert node_keys(nodes, tmp_path)["d"] == changed["d"]
    # a working copy is never reusable
    nodes[0].module.dirty = True
    assert node_keys(nodes, tmp_path)["d"] != node_keys(nodes, tmp_path)["d"]

    nodes[0].module.dirty = False
    nodes[1].parent_id = "d"
    model = NS(
        id="b",
        get_version=lambda: "1",
        summary_hash=lambda: "0" * 64,
        get_stages=lambda: {"data": 0, "method": 0},
    )
    write_nodes(nodes, model, tmp_path, unkeyed={"m"})
    meta = json.loads((tmp_path / NODES_FILE).read_text())
    assert meta["stages"] == ["data", "method"]
    assert [n["keyed"] for n in meta["nodes"]] == [True, False]
    assert meta["nodes"][1]["parents"] == ["d"]


@pytest.mark.short
def test_store_dir_prefers_the_local_config(tmp_path, monkeypatch):
    from omnibenchmark.config import LOCAL_CONFIG
    from omnibenchmark.slices import store_dir

    monkeypatch.setattr(
        "omnibenchmark.config.ConfigAccessor.get", lambda self, s, k: None
    )
    assert store_dir(tmp_path) == tmp_path / "snapshots"
    monkeypatch.undo()
    (tmp_path / LOCAL_CONFIG).parent.mkdir(parents=True)
    (tmp_path / LOCAL_CONFIG).write_text("[snapshots]\npath = cache\n")
    assert store_dir(tmp_path) == tmp_path / "cache"


def _run(tmp_path):
    """A finished run: f -> d1, d2 -> m1, m2, every node keyed."""
    out = tmp_path / "out"
    meta = _meta() | dict(benchmark="b", version="1", plan_hash="0" * 64)
    meta["nodes"] = meta["nodes"][:5]  # no summary
    for n in meta["nodes"]:
        n["outputs"] = [f"{n['dir']}/o"]
        d = out / n["dir"]
        d.mkdir(parents=True)
        (d / "o").write_text(n["id"])
        (d / ".key").write_text(n["key"])
    (out / NODES_FILE).parent.mkdir(parents=True)
    (out / NODES_FILE).write_text(json.dumps(meta))
    return out, meta


@pytest.mark.short
def test_pack_and_use_grouped_and_based_snapshots(tmp_path):
    out, meta = _run(tmp_path)
    lineage = {"inputs": [str(out.resolve() / "x/fetch.f/o")], "n": 1}
    (out / "x/data.d1/lineage.json").write_text(json.dumps(lineage))
    store = tmp_path / "store"

    base = pack(out, store, until="fetch")
    assert pack(out, store, until="fetch") == [base[0].replace("created", "exists ")]
    grouped = pack(out, store, until="method", group_by="data", base_until="fetch")
    assert len(grouped) == 2 and all("~" in g for g in grouped)
    with pytest.raises(ValueError, match="no node of stage"):
        pack(out, store, group_by="nope")
    with pytest.raises(ValueError, match="selects no nodes"):
        pack(out, store, until="fetch", base_until="fetch")

    index = (store / "README.md").read_text()
    assert index.count("\n| `b-1-") == 3 and "up to `fetch`" in index

    d1 = next(p for p in store.iterdir() if ".d1." in p.name)
    with tarfile.open(d1) as tar:
        names = tar.getnames()
        assert "x/fetch.f/o" not in names  # the base holds it
        body = json.load(tar.extractfile("x/data.d1/lineage.json"))
    assert body == {"inputs": ["x/fetch.f/o"], "n": 1}

    fresh = tmp_path / "fresh"
    (fresh / NODES_FILE).parent.mkdir(parents=True)
    (fresh / NODES_FILE).write_text(json.dumps(meta))
    dry = use_snapshots(fresh, store, apply=False)
    assert all(line.startswith("would use") for line in dry) and len(dry) == 3
    assert not (fresh / "x").exists()
    used = use_snapshots(fresh, store)
    assert sorted(line.split(": ")[1] for line in used) == [
        "1 nodes",
        "2 nodes",
        "2 nodes",
    ]
    assert (fresh / "x/method.m2/o").read_text() == "m2"

    # a based file without its base is skipped, not half-applied
    (store / base[0].split()[-1].rsplit("/", 1)[-1]).unlink()
    (fresh2 := tmp_path / "fresh2").mkdir()
    (fresh2 / ".metadata").mkdir()
    (fresh2 / NODES_FILE).write_text(json.dumps(meta))
    skipped = use_snapshots(fresh2, store)
    assert len(skipped) == 2 and all("base slice is missing" in s for s in skipped)


@pytest.mark.short
def test_pack_refuses_missing_outputs(tmp_path):
    out, _ = _run(tmp_path)
    (out / "x/data.d1/o").unlink()
    with pytest.raises(ValueError, match="missing declared outputs"):
        pack(out, tmp_path / "s")


@pytest.mark.short
@pytest.mark.skipif(
    not (shutil.which("mksquashfs") and shutil.which("unsquashfs")),
    reason="needs squashfs-tools",
)
def test_squashfs_roundtrip_without_fuse(tmp_path, monkeypatch):
    import omnibenchmark.slices as slices

    monkeypatch.setattr(slices, "_squashfuse", lambda: None)
    out, meta = _run(tmp_path)
    store = tmp_path / "store"
    (line,) = pack(out, store, until="data", squashfs=True)
    image = Path(line.split()[-1])
    assert slices.stored_keys(image, ["x/fetch.f", "x/nope"]) == {"x/fetch.f": "f"}

    fresh = tmp_path / "fresh"
    (fresh / ".metadata").mkdir(parents=True)
    (fresh / NODES_FILE).write_text(json.dumps(meta))
    assert use_snapshots(fresh, store) == [f"extracted {image.name}: 3 nodes"]
    assert (fresh / "x/data.d2/o").read_text() == "d2"


@pytest.mark.short
def test_mount_links_files_and_keeps_mtimes(tmp_path, monkeypatch):
    import omnibenchmark.slices as slices

    calls = []
    monkeypatch.setattr(slices, "_squashfuse", lambda: "squashfuse_ll")
    monkeypatch.setattr(slices.os.path, "ismount", lambda p: True)
    monkeypatch.setattr(
        slices.subprocess,
        "run",
        lambda cmd, **kw: calls.append(cmd) or NS(returncode=len(calls) % 2),
    )
    out = tmp_path / "out"
    mnt = out / slices.MOUNTS_DIR / "s.sqfs"
    (mnt / "a").mkdir(parents=True)
    (mnt / "a" / "f").write_text("1")
    os.utime(mnt / "a" / "f", (1, 1))
    assert slices._mount(tmp_path / "s.sqfs", out)
    link = out / "a" / "f"
    assert link.is_symlink() and link.read_text() == "1"
    assert link.lstat().st_mtime == 1
    assert slices._mount(tmp_path / "s.sqfs", out)  # again: links are kept

    # a busy mount is detached lazily
    assert slices.unmount(out) == ["s.sqfs"]
    assert calls == [["fusermount", "-u", str(mnt)], ["fusermount", "-uz", str(mnt)]]

    monkeypatch.setattr(slices, "_squashfuse", lambda: None)
    assert not slices._mount(tmp_path / "s.sqfs", out)


@pytest.mark.short
def test_cli_archive_snapshot_and_unmount(tmp_path, monkeypatch):
    from click.testing import CliRunner

    from omnibenchmark.cli.archive import archive
    from omnibenchmark.cli.slice import slice_group

    out, _ = _run(tmp_path)
    plan = tmp_path / "plan.yaml"
    plan.write_text("")
    monkeypatch.setattr("omnibenchmark.slices.store_dir", lambda p: p / "snapshots")
    cli = CliRunner()

    ok = cli.invoke(archive, [str(plan), "--out-dir", str(out), "--until", "data"])
    assert ok.exit_code == 0 and ok.output.startswith("created"), ok.output
    bad = cli.invoke(archive, [str(plan), "--out-dir", str(out), "--group-by", "x"])
    assert bad.exit_code == 1 and "no node of stage" in bad.output
    mixed = cli.invoke(archive, [str(plan), "--snapshot", "--dry-run"])
    assert mixed.exit_code == 2 and "a snapshot takes only" in mixed.output

    assert cli.invoke(slice_group, ["unmount", "--out-dir", str(out)]).output == ""
