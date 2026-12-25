# The service: registry and queue of runs

`moose-rs serve` keeps the runs of one folder: it makes them from inputs, queues them, starts each
as a child process, passes on its events and keeps its results (`SPECS.md` §19.1, decisions D20
to D22). The code is in `crates/mrs-control` (`registry`, `service`, `upstream`); clients are
`crates/mrs-sdk` (Rust) and `python/` (the package `moose_rs`).

```bash
target/release/moose-rs serve FOLDER [--port N] [--at-once N] [--upstream-exe FILE]... [--solver FILE]
```

## A run

A run is made from an input and overrides (`Block/parameter=value`). It gets

* an identifier, `r0001`, `r0002`, ... in the order of making;
* a state: `queued`, `running`, `finished`, `failed` or `cancelled`;
* a folder `FOLDER/.moose-rs/runs/<id>` with a copy of the input, `log.txt` (the console),
  `events.jsonl` (the records of the stream), `run.json` (the provenance) and the result files;
* provenance: SHA-256 of the input, overrides, engine, executable, version of the service,
  times of making, start and end, exit code, and for a failed run the last lines of its console.

The input is either a file below `FOLDER`, named relative to it, or a text sent with a name. A
file is solved where it lies, so that the meshes and inputs it names are found, and its outputs
are sent to the folder of the run by `Outputs/file_base`; if the file has changed between making
and start, the run fails and says so. A text is written into the folder of the run and solved
there. An output block with a `file_base` of its own writes where it says.

At most `--at-once` runs are solved at the same time (default 1; each uses all cores unless the
run asks for `threads`). The others wait and are started in the order they were made.

Commands: **cancel** takes a waiting run out of the queue; a run that is being solved gets the
command `stop` of `docs/PANEL.md`, ends after its present time step with its final output and
becomes `cancelled`. With `force` its process is ended at once. **checkpoint** sends the command
`checkpoint`.

When the service is shut down, its runs are ended. A service that is started again for the same
folder lists the earlier runs with their records and files; runs that were not over are marked
as failed or cancelled with that reason, and numbering goes on.

## The interface

HTTP/1.1, one request per connection. Bodies and answers are JSON unless stated.

| Request | Answer |
|---|---|
| `GET /` | `service`, `version`, `folder`, `solver`, `at_once`, `engines`, `upstream` |
| `GET /schema` | the classes and their parameters, as `moose-rs --json` |
| `POST /runs` | body `{"input": "a.i"}` or `{"name": "a.i", "text": "..."}`, and optionally `overrides` (list of texts), `engine` (`native`, `upstream`), `upstream_exe`, `threads`; answer 201 with the run |
| `GET /runs` | all runs, the oldest first |
| `GET /runs/{id}` | one run |
| `POST /runs/{id}/cancel` | optional body `{"force": true}`; the run |
| `POST /runs/{id}/checkpoint` | `{"asked": "checkpoint"}` |
| `GET /runs/{id}/events` | the stream, see below; `?from=N` starts at record `N`, `?kinds=step,log` selects |
| `GET /runs/{id}/files` | `[{"name", "size"}]` of the folder of the run |
| `GET /runs/{id}/files/{name}` | the bytes of one file |
| `POST /shutdown` | ends the runs and the service |

A refusal is `{"error": "..."}` with status 400 (not understood), 401 (token), 403 (name of the
server), 404 (no such run or file), 405, 413, 422 (understood and refused, with the reason) or
431.

**The stream** is `text/event-stream` (server-sent events). Each record of a run has a number
`seq` from zero without gaps:

```
id: 17
event: nonlinear
data: {"kind":"nonlinear","iteration":1,"norm":3.2e-07}
```

Kinds are the events of `docs/PANEL.md` (`step`, `nonlinear`, `linear`, `solved`, `values`,
`contraction`, `finished`) with the same fields, `log` (`line`, a line of the console) and
`status` (`status`, a change of state). The stream of a run that is over ends with
`event: end` and `data: {"status": ..., "next": N}`; until then a comment line is sent every
five seconds without news. A reader that lost its connection asks again with `from` or the
header `Last-Event-ID`. Server-sent events were chosen over WebSocket because the stream goes one
way and needs nothing beyond HTTP (decision D22).

**Arrays** of fields never travel as JSON: result files (Exodus, CSV, checkpoints) are sent as
their bytes. The `values` event holds the postprocessors of one step, as in decision D20.

## Who may use it

Who can use the service can start programs on this machine and read the files of its runs.

* It listens on `127.0.0.1` only; there is no option for another address. From another machine
  use an SSH tunnel.
* Every request needs the token, in the header `x-moose-rs-token` or as
  `Authorization: Bearer`. The token is 24 bytes from `/dev/urandom` (or `MOOSE_RS_TOKEN` of at
  least 16 characters, for tests). It is not printed: it is written with the address to
  `FOLDER/.moose-rs/service.json`, which is created with mode 0600. Tokens are compared in
  constant time.
* A request whose `Host` is not a name of this machine is refused, so a page of another site
  cannot reach the service under its own name (DNS rebinding). No answer allows another origin
  to read it.
* Inputs and files are named relative to their folder; a path that leaves it, also through a
  link, is refused. Overrides must have the form `name=value` and cannot be options.
* The upstream engine runs only executables that were named when the service was started.
* Requests are bounded: 16 KiB of headers, 64 MiB of body, 64 connections, 15 s to arrive.
* Every call that changes something (`serve`, `create`, `cancel`, `checkpoint`, `shutdown`) is
  appended to `FOLDER/.moose-rs/audit.log` as a line of JSON with its time, before it is done; a
  call that cannot be recorded is refused.

The connection is not encrypted, and the token of a service gives all its rights: there are no
scopes per client and no budgets yet.

## The upstream engine (decision D21)

An input that needs classes that are not ported ends with the structured error
`*** NOT PORTED ***`, which now names this option. It is never taken for you:

```bash
moose-rs run --engine upstream --upstream-exe /path/to/moose_test-opt -i input.i [Block/param=value ...]
moose-rs serve FOLDER --upstream-exe /path/to/moose_test-opt     # then {"input": "input.i", "engine": "upstream"}
```

The executable is an unmodified MOOSE application that you built (for the reference build:
`oracle/moose/test/moose_test-opt`, with `DYLD_LIBRARY_PATH=oracle/moose/petsc/arch-full/lib`).
It is started as a child process on the same input with `--color off`. Its console is passed on
line by line, and these lines become events:

| Line of MOOSE | Event |
|---|---|
| `Time Step 3, time = 0.3, dt = 0.1` | `step` |
| ` 2 Nonlinear \|R\| = 1.351834e-11` | `nonlinear` |
| `      4 Linear \|R\| = 1.366911e-06` | `linear` |
| ` Solve Converged!`, ` Solve Did NOT Converge!` | `solved` |
| the last row of a table after `Postprocessor Values:` | `values` |
| the end of the process | `finished`, with `ok` if the exit code is zero |

With `--events` the command prints the events as records beside the console, like a native run.
In the service the process runs in the folder of the run, where its result files and its
`.jitcache` are left. MOOSE takes no commands: cancel ends the process, checkpoint is refused.
Nothing is linked: the boundary between the Rust and the C++ side is a process and a text that
is parsed, and what does not parse is a line of the log.

Not translated: the contraction factor of coupled applications, wide postprocessor tables that
MOOSE splits, and events of sub-applications apart from their console.

## Clients

**Rust**, `crates/mrs-sdk`:

```rust
use mrs_sdk::{Client, Request};
let service = Client::start("work".as_ref(), &Default::default())?;   // or Client::connect
let run = service.create(&Request::file("heat_block.i"))?;
for record in service.events(&run.id, 0)? { println!("{}", record?.data()); }
let table = service.csv(&run.id, "heat_block_out.csv")?;
```

`mrs_sdk::extend` is the way to add classes of one's own: a term that implements `Weak`, its
parameters, a builder and an entry of a `Class` table, handed to `register`. A complete kernel
with its verification is `crates/mrs-sdk/examples/own_kernel.rs`
(`cargo run -p mrs-sdk --example own_kernel`).

**Python**, `python/` (plain Python, standard library only; `PYTHONPATH=python` or
`pip install ./python`):

```python
import moose_rs
with moose_rs.Service.start("work", solver="target/release/moose-rs") as service:
    run = service.create("heat_block.i", overrides=["Executioner/end_time=100"])
    for event in run.events():
        if event["kind"] == "step":
            print(event["step"], event["time"])
    print(run.csv("heat_block_out.csv")["T_max"])     # a list of numbers
    print(sorted(service.schema())[:5])
```

## Tests

```bash
cargo test -p mrs-control                       # protocol, registry and queue with a stand-in solver
cargo build -p mrs-cli && cargo test -p mrs-sdk # service, client and upstream engine with the real solver
python3 -m pytest python/tests                  # the Python package against the service
```

The test of the upstream engine needs the reference build and is skipped with a message if
`oracle/moose/test/moose_test-opt` is absent.

## Not there yet

The definition in gRPC with generated HTTP and MCP surfaces, WebSocket, the resources
`/runs/{id}/controls`, `/runs/{id}/fields` and `/models`, fork and recover of a run, budgets and
scopes per client, launchers for MPI and schedulers, removal of old runs, and the workbench and
the terminal panel as clients of this service (they still start their solver themselves).
