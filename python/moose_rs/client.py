# This file is part of moose-rs. Copyright (C) 2026 Gaussian R&D Team.
# Licensed under LGPL 2.1, see LICENSE.
"""The service of moose-rs from Python: runs, their events, their files, the schema."""

from __future__ import annotations

import http.client
import json
import math
import os
import shutil
import subprocess
import time
from pathlib import Path
from typing import Any, Dict, Iterator, List, Optional, Sequence
from urllib.parse import quote

OWN = ".moose-rs"
TOKEN = "x-moose-rs-token"
OVER = ("finished", "failed", "cancelled")


class ServiceError(Exception):
    """The service cannot be reached or started, or its answer is not understood."""


class Refused(ServiceError):
    """The service refused a request; ``status`` is that of HTTP."""

    def __init__(self, status: int, message: str):
        super().__init__(f"refused ({status}): {message}")
        self.status = status
        self.message = message


def find_solver(solver: Optional[os.PathLike] = None) -> str:
    """The program ``moose-rs``: the one given, ``MOOSE_RS_SOLVER``, or one of the search path."""
    found = solver or os.environ.get("MOOSE_RS_SOLVER") or shutil.which("moose-rs")
    if not found:
        raise ServiceError(
            "the program moose-rs was not found; build it with 'cargo build --release -p mrs-cli' "
            "and name it with solver=... or MOOSE_RS_SOLVER"
        )
    return str(found)


def read_csv(text: str) -> Dict[str, List[float]]:
    """A CSV file as MOOSE writes it: the names of the columns, then lines of numbers.

    A cell that is no number becomes not-a-number.
    """
    lines = [line for line in text.splitlines() if line.strip()]
    if not lines:
        return {}
    names = [n.strip() for n in lines[0].split(",")]
    columns: Dict[str, List[float]] = {n: [] for n in names}
    for line in lines[1:]:
        cells = line.split(",")
        for i, name in enumerate(names):
            try:
                columns[name].append(float(cells[i]))
            except (IndexError, ValueError):
                columns[name].append(math.nan)
    return columns


class Service:
    """A connection to a service. One that this object started ends with ``close``."""

    def __init__(self, address: str, token: str, process: Optional[subprocess.Popen] = None):
        self.address = address
        self._token = token
        self._process = process

    # -- finding or starting the service

    @classmethod
    def connect(cls, folder: os.PathLike = ".") -> "Service":
        """Connects to the service that runs for ``folder``, by the file it wrote there."""
        service = cls._read(Path(folder), None)
        service.hello()
        return service

    @classmethod
    def _read(cls, folder: Path, process: Optional[int]) -> "Service":
        file = folder / OWN / "service.json"
        try:
            told = json.loads(file.read_text())
            address, token = told["address"], told["token"]
        except (OSError, ValueError, KeyError, TypeError) as e:
            raise ServiceError(f"{file}: {e!r}; start a service with 'moose-rs serve {folder}'") from e
        if process is not None and told.get("process") != process:
            raise ServiceError(f"{file} is of another process")
        return cls(str(address), str(token))

    @classmethod
    def start(
        cls,
        folder: os.PathLike = ".",
        solver: Optional[os.PathLike] = None,
        at_once: int = 1,
        upstream: Sequence[os.PathLike] = (),
        env: Optional[Dict[str, str]] = None,
        patience: float = 30.0,
    ) -> "Service":
        """Starts ``moose-rs serve`` for ``folder`` and connects to it.

        ``upstream`` names MOOSE executables that runs may use as upstream engine; ``env`` adds
        variables to the environment of the service and its runs, for instance their library path.
        """
        folder = Path(folder)
        program = find_solver(solver)
        command = [program, "serve", str(folder), "--at-once", str(max(1, int(at_once)))]
        for exe in upstream:
            command += ["--upstream-exe", str(exe)]
        (folder / OWN).mkdir(parents=True, exist_ok=True)
        log = folder / OWN / "service.log"
        # the token comes by the file; one in the environment would be inherited by all
        environment = {k: v for k, v in os.environ.items() if k != "MOOSE_RS_TOKEN"}
        environment.update(env or {})
        with open(log, "wb") as complaints:
            try:
                process = subprocess.Popen(
                    command, stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL, stderr=complaints, env=environment
                )
            except OSError as e:  # no such program, or not executable: the same kind of error as the others
                raise ServiceError(f"cannot start '{program}': {e.strerror or e}") from e
        until = time.monotonic() + patience
        while True:
            try:
                service = cls._read(folder, process.pid)
                service.hello()
                service._process = process
                return service
            except ServiceError:
                pass
            ended = process.poll() is not None
            if ended or time.monotonic() > until:
                process.kill()
                process.wait()
                why = log.read_text(errors="replace").strip()
                raise ServiceError(why or f"'{program} serve' " + ("ended at once" if ended else "did not answer in time"))
            time.sleep(0.05)

    def close(self) -> None:
        """Ends a service that this object started, with its runs."""
        process, self._process = self._process, None
        if process is None:
            return
        try:
            self.shutdown()
        except ServiceError:
            pass
        try:
            process.wait(timeout=15)
        except subprocess.TimeoutExpired:
            process.kill()
            process.wait()

    def shutdown(self) -> None:
        """Asks the service to end all runs and itself."""
        self._json("POST", "/shutdown")

    def __enter__(self) -> "Service":
        return self

    def __exit__(self, *_: Any) -> None:
        self.close()

    # -- requests

    def _open(self, method: str, path: str, body: Optional[dict] = None) -> http.client.HTTPResponse:
        host, _, port = self.address.rpartition(":")
        data = None if body is None else json.dumps(body).encode()
        try:
            connection = http.client.HTTPConnection(host, int(port), timeout=60)
            connection.request(method, path, body=data, headers={TOKEN: self._token, "Connection": "close"})
            return connection.getresponse()
        except (OSError, http.client.HTTPException, ValueError) as e:
            raise ServiceError(f"the service at {self.address} cannot be reached: {e!r}") from e

    def _bytes(self, method: str, path: str, body: Optional[dict] = None) -> bytes:
        response = self._open(method, path, body)
        try:
            data = response.read()
        except (OSError, http.client.HTTPException) as e:
            raise ServiceError(f"the answer broke off: {e!r}") from e
        finally:
            response.close()
        if not 200 <= response.status < 300:
            raise _refused(response.status, data)
        return data

    def _json(self, method: str, path: str, body: Optional[dict] = None) -> Any:
        data = self._bytes(method, path, body)
        try:
            return json.loads(data)
        except ValueError as e:
            raise ServiceError(f"the answer is not JSON: {e}") from e

    def hello(self) -> dict:
        """The service: ``version``, ``folder``, ``solver``, ``engines``."""
        return self._json("GET", "/")

    def schema(self) -> dict:
        """The classes of the solver and their parameters, as ``moose-rs --json`` prints them."""
        return self._json("GET", "/schema")

    def create(
        self,
        input: Optional[str] = None,
        *,
        text: Optional[str] = None,
        name: Optional[str] = None,
        overrides: Sequence[str] = (),
        engine: str = "native",
        upstream_exe: Optional[os.PathLike] = None,
        threads: Optional[int] = None,
    ) -> "Run":
        """Makes a run; it is solved when its turn comes.

        ``input`` is a file below the folder of the service, named relative to it. Instead, an
        input can be sent as ``text`` under a ``name`` that ends in ``.i``. ``overrides`` are
        ``Block/parameter=value`` as on the command line. ``engine="upstream"`` solves with an
        unmodified MOOSE executable that the service was started with.
        """
        body: Dict[str, Any] = {"overrides": list(overrides), "engine": engine}
        if text is not None:
            body.update(name=name, text=text)
        else:
            body["input"] = input
        if upstream_exe is not None:
            body["upstream_exe"] = str(upstream_exe)
        if threads is not None:
            body["threads"] = threads
        return Run(self, self._json("POST", "/runs", body))

    def run(self, input: Optional[str] = None, **how: Any) -> "Run":
        """Makes a run and waits until it is over."""
        run = self.create(input, **how)
        run.wait()
        return run

    def runs(self) -> List["Run"]:
        """All runs, the oldest first."""
        return [Run(self, info) for info in self._json("GET", "/runs")]

    def get(self, id: str) -> "Run":
        return Run(self, self._json("GET", f"/runs/{quote(id, safe='')}"))


def _refused(status: int, data: bytes) -> Refused:
    try:
        message = json.loads(data)["error"]
    except (ValueError, KeyError, TypeError):
        message = data.decode(errors="replace")
    return Refused(status, str(message))


class Run:
    """A run of the service. ``info`` is its description when it was last asked for."""

    def __init__(self, service: Service, info: dict):
        self._service = service
        self.info = info
        self.id: str = info["id"]

    def __repr__(self) -> str:
        return f"Run({self.id!r}, {self.info.get('status')!r})"

    @property
    def _path(self) -> str:
        return f"/runs/{quote(self.id, safe='')}"

    def refresh(self) -> dict:
        """Asks the service for the description: state, times, hash of the input, message."""
        self.info = self._service._json("GET", self._path)
        return self.info

    @property
    def status(self) -> str:
        """``queued``, ``running``, ``finished``, ``failed`` or ``cancelled``, asked now."""
        return self.refresh()["status"]

    def events(self, start: int = 0, kinds: Optional[Sequence[str]] = None) -> Iterator[dict]:
        """The records of the run from number ``start`` on, as they come, until it is over.

        Each is a dictionary with ``seq`` and ``kind``: ``step`` (``step``, ``time``, ``dt``),
        ``nonlinear`` and ``linear`` (``iteration``, ``norm``), ``solved`` (``converged``),
        ``values`` (``time``, ``names``, ``values``), ``contraction`` (``factor``), ``finished``
        (``ok``), ``log`` (``line``) and ``status`` (``status``). ``kinds`` selects some.
        A stream that breaks is taken up where it broke.
        """
        following = start
        while True:
            path = f"{self._path}/events?from={following}"
            if kinds:
                path += "&kinds=" + quote(",".join(kinds), safe="")
            response = self._service._open("GET", path)
            if response.status != 200:
                data = response.read()
                response.close()
                raise _refused(response.status, data)
            over = False
            try:
                for event in _server_sent(response):
                    if event.get("event") == "end":
                        over = True
                        break
                    if "id" not in event or "data" not in event:
                        continue
                    try:
                        record = json.loads(event["data"])
                        record["seq"] = int(event["id"])
                    except (ValueError, TypeError) as e:
                        raise ServiceError(f"a record of the stream is not understood: {e}") from e
                    following = record["seq"] + 1
                    yield record
            except (OSError, http.client.HTTPException):
                # the connection broke: go on after the last record that arrived
                pass
            finally:
                response.close()
            if over:
                return
            time.sleep(0.2)

    def wait(self) -> str:
        """Waits until the run is over; gives its final state."""
        for _ in self.events(kinds=["status"]):
            pass
        return self.refresh()["status"]

    def cancel(self, force: bool = False) -> dict:
        """Ends the run: after its present time step, or at once with ``force``."""
        self.info = self._service._json("POST", f"{self._path}/cancel", {"force": bool(force)})
        return self.info

    def checkpoint(self) -> None:
        """Asks the run for a checkpoint after its present time step."""
        self._service._json("POST", f"{self._path}/checkpoint")

    def files(self) -> Dict[str, int]:
        """The files in the folder of the run: name and size in bytes."""
        return {f["name"]: f["size"] for f in self._service._json("GET", f"{self._path}/files")}

    def read(self, name: str) -> bytes:
        """The bytes of a file of the run."""
        return self._service._bytes("GET", f"{self._path}/files/{quote(name, safe='/')}")

    def csv(self, name: str) -> Dict[str, List[float]]:
        """A CSV file of the run: for each column its name and its numbers as a list."""
        return read_csv(self.read(name).decode(errors="replace"))

    def log(self) -> str:
        """The console of the run."""
        return self.read("log.txt").decode(errors="replace") if "log.txt" in self.files() else ""


def _server_sent(response: http.client.HTTPResponse) -> Iterator[Dict[str, str]]:
    """Events of a stream: fields up to an empty line. Lines with ':' first are comments."""
    event: Dict[str, str] = {}
    while True:
        line = response.readline()
        if not line:
            return
        text = line.decode(errors="replace").rstrip("\r\n")
        if not text:
            if event:
                yield event
            event = {}
        elif not text.startswith(":"):
            field, _, value = text.partition(": ")
            event[field] = event[field] + "\n" + value if field in event else value
