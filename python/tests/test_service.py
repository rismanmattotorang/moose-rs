# This file is part of moose-rs. Copyright (C) 2026 Gaussian R&D Team.
# Licensed under LGPL 2.1, see LICENSE.
"""moose_rs against a running service: examples/heat_block.i from input to numbers."""

import hashlib
import http.client
import json
import math
import stat

import pytest

import moose_rs


def test_run_events_and_results(service, folder):
    run = service.create("heat_block.i")
    assert run.id == "r0001"
    assert run.info["input_sha256"] == hashlib.sha256((folder / "heat_block.i").read_bytes()).hexdigest()
    events = list(run.events())
    assert [e["seq"] for e in events] == list(range(len(events)))
    kinds = [e["kind"] for e in events]
    assert kinds[:2] == ["status", "status"] and kinds[-1] == "status"
    assert events[-1]["status"] == "finished"
    # 300 s in steps of 10 s
    steps = [e for e in events if e["kind"] == "step"]
    assert [s["step"] for s in steps] == list(range(1, 31))
    assert steps[-1]["time"] == pytest.approx(300.0) and steps[0]["dt"] == pytest.approx(10.0)
    assert sum(e["kind"] == "nonlinear" for e in events) >= 30
    assert all(e["converged"] for e in events if e["kind"] == "solved")
    assert [e["ok"] for e in events if e["kind"] == "finished"] == [True]
    values = [e for e in events if e["kind"] == "values"]
    assert values[-1]["names"] == ["T_max", "T_mean"]

    info = run.refresh()
    assert info["status"] == "finished" and info["exit_code"] == 0
    assert info["created"] <= info["started"] <= info["ended"]

    # the results are in the folder of the run, not beside the input
    files = run.files()
    for name in ("heat_block.i", "heat_block_out.csv", "heat_block_out.e", "log.txt", "run.json", "events.jsonl"):
        assert files[name] > 0, name
    assert not (folder / "heat_block_out.csv").exists()
    assert run.read("heat_block.i") == (folder / "heat_block.i").read_bytes()
    assert run.read("heat_block_out.e")[:3] == b"CDF"

    table = run.csv("heat_block_out.csv")
    assert list(table) == ["time", "T_max", "T_mean"]
    assert isinstance(table["T_max"], list) and len(table["T_max"]) == 31
    assert table["time"][0] == 0.0 and table["time"][-1] == 300.0
    # the first row is written before the postprocessors have run; the reference MOOSE writes
    # zeros there too. The block then starts at 300 K and is heated.
    assert table["T_max"][0] == 0.0
    assert table["T_max"][-1] > table["T_mean"][-1] > 300.0
    # the stream told the same numbers as the file
    assert values[-1]["values"] == pytest.approx([table["T_max"][-1], table["T_mean"][-1]], rel=1e-5)
    assert "Solve Converged!" in run.log() or "converged" in run.log().lower()

    # a part of the stream, and only some kinds
    later = list(run.events(start=len(events) - 1))
    assert later == events[-1:]
    assert {e["kind"] for e in run.events(kinds=["step", "finished"])} == {"step", "finished"}


def test_schema(service):
    schema = service.schema()
    assert "Diffusion" in schema and "MatDiffusion" in schema
    diffusivity = schema["MatDiffusion"]["diffusivity"]
    assert {"type", "required", "description"} <= set(diffusivity)
    hello = service.hello()
    assert hello["service"] == "moose-rs" and hello["engines"] == ["native"]


def test_overrides_and_text(service):
    run = service.run("heat_block.i", overrides=["Executioner/end_time=20"])
    assert run.info["status"] == "finished"
    assert run.csv("heat_block_out.csv")["time"] == [0.0, 10.0, 20.0]
    text = "[Mesh]\n  type = GeneratedMesh\n  dim = 1\n  nx = 4\n[]\n[Variables]\n  [u]\n  []\n[]\n" \
           "[Kernels]\n  [d]\n    type = Diffusion\n    variable = u\n  []\n[]\n" \
           "[BCs]\n  [l]\n    type = DirichletBC\n    variable = u\n    boundary = left\n    value = 0\n  []\n" \
           "  [r]\n    type = DirichletBC\n    variable = u\n    boundary = right\n    value = 2\n  []\n[]\n" \
           "[Postprocessors]\n  [mean]\n    type = ElementAverageValue\n    variable = u\n  []\n[]\n" \
           "[Executioner]\n  type = Steady\n[]\n[Outputs]\n  csv = true\n[]\n"
    run = service.run(text=text, name="line.i")
    assert run.info["status"] == "finished", run.log()
    assert run.csv("line_out.csv")["mean"][-1] == pytest.approx(1.0)


def test_queue_and_cancel(service):
    # one at a time: the second waits and is taken out of the queue; the first is told to stop
    first = service.create("heat_block.i", overrides=["Executioner/end_time=1e6"])
    second = service.create("heat_block.i")
    third = service.create("heat_block.i", overrides=["Executioner/end_time=10"])
    assert [r.id for r in service.runs()] == ["r0001", "r0002", "r0003"]
    assert second.status == "queued" and third.status == "queued"
    assert second.cancel()["status"] == "cancelled"
    for event in first.events(kinds=["step"]):
        if event["step"] == 2:
            first.cancel()
    assert first.status == "cancelled"
    # it stopped after a step, with its output
    time = first.csv("heat_block_out.csv")["time"]
    assert 20.0 <= time[-1] < 1e6
    assert third.wait() == "finished"
    assert second.refresh()["started"] is None
    assert first.info["ended"] <= third.info["started"]


def test_failures_are_told(service):
    run = service.run("heat_block.i", overrides=["Kernels/source/type=NoSuchKernel"])
    assert run.info["status"] == "failed" and run.info["exit_code"] != 0
    assert "NoSuchKernel" in run.info["message"]
    with pytest.raises(moose_rs.Refused) as refused:
        service.create("../outside.i")
    assert refused.value.status == 422 and "outside" in refused.value.message
    with pytest.raises(moose_rs.Refused) as refused:
        service.create("heat_block.i", overrides=["--mesh-only"])
    assert refused.value.status == 422
    with pytest.raises(moose_rs.Refused) as refused:
        service.create("heat_block.i", engine="upstream")
    assert "--upstream-exe" in refused.value.message
    with pytest.raises(moose_rs.Refused) as refused:
        service.get("r0042")
    assert refused.value.status == 404
    with pytest.raises(moose_rs.Refused) as refused:
        run.read("../../audit.log")
    assert refused.value.status == 404


def test_only_who_has_the_token_is_answered(service, folder):
    told = folder / ".moose-rs" / "service.json"
    assert stat.S_IMODE(told.stat().st_mode) == 0o600
    token = json.loads(told.read_text())["token"]
    assert len(token) >= 32

    def ask(headers, method="GET", path="/runs"):
        host, _, port = service.address.rpartition(":")
        connection = http.client.HTTPConnection(host, int(port), timeout=10)
        connection.request(method, path, headers=headers)
        response = connection.getresponse()
        return response.status, response.read()

    assert ask({moose_rs.client.TOKEN: token})[0] == 200
    assert ask({"Authorization": "Bearer " + token})[0] == 200
    assert ask({})[0] == 401
    assert ask({moose_rs.client.TOKEN: token[:-1] + "x"})[0] == 401
    assert ask({moose_rs.client.TOKEN: token}, method="POST", path="/runs/r0001/cancel")[0] == 404
    # a page of another site reaches the service under another name (DNS rebinding)
    assert ask({moose_rs.client.TOKEN: token, "Host": "example.org"})[0] == 403
    assert ask({moose_rs.client.TOKEN: token, "Host": "example.org:80"}, path="/")[0] == 403
    assert ask({moose_rs.client.TOKEN: token}, method="DELETE")[0] == 405
    # nothing of this made a run, and the wrong client learns nothing
    assert service.runs() == []
    with pytest.raises(moose_rs.Refused):
        moose_rs.Service(service.address, "0" * 48).hello()

    # a second client finds the service by its file; every change is in the audit log
    other = moose_rs.Service.connect(folder)
    run = other.run("heat_block.i", overrides=["Executioner/end_time=10"])
    run.cancel()
    audit = [json.loads(line) for line in (folder / ".moose-rs" / "audit.log").read_text().splitlines()]
    assert [a["call"] for a in audit] == ["serve", "create", "cancel"]
    assert audit[1]["input"] == "heat_block.i" and audit[1]["input_sha256"] == run.info["input_sha256"]


def test_csv_and_missing_service(tmp_path):
    table = moose_rs.read_csv("time,a\n0,1\n1,x\n2\n")
    assert table["time"] == [0.0, 1.0, 2.0] and table["a"][0] == 1.0
    assert math.isnan(table["a"][1]) and math.isnan(table["a"][2])
    assert moose_rs.read_csv("") == {}
    with pytest.raises(moose_rs.ServiceError, match="moose-rs serve"):
        moose_rs.Service.connect(tmp_path)
    with pytest.raises(moose_rs.ServiceError):
        moose_rs.Service.start(tmp_path, solver=tmp_path / "no-such-program", patience=2)
