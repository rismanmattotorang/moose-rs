# Control plane and terminal panel

## Events and commands

A run started with `--events` reports what happens as typed events and takes commands:

```bash
target/release/moose-rs -i input.i --events
```

Each event is one record of a JSON text sequence (RFC 7464) on the standard output: the record
separator, a JSON object, a line feed. Lines without the separator are the console as before.

| Event | Fields |
|---|---|
| `step` | `step`, `time`, `dt` |
| `nonlinear`, `linear` | `iteration`, `norm` |
| `solved` | `converged` |
| `values` | `time`, `names`, `values` of the postprocessors |
| `contraction` | `factor` observed in a fixed-point iteration between applications |
| `finished` | `ok` |

Commands are single words on the standard input: `stop` ends the run after the present time step
with its final output, `checkpoint` writes a checkpoint after the present step if the input has a
checkpoint output. A run looks at commands only when a step has ended. Anything else on the input
is ignored; a record that is not an event is counted by the reader and never acted on.

The crate `mrs-control` holds this protocol, the handle of a run as a child process
(`mrs_control::Run`, which appends every command it sends to an audit log), the state a panel
shows (`History`) and the reduction of a series to the width of a display (`decimate`): of the
points in each column the first, lowest, highest and last are kept, so a spike is never hidden.

## Terminal panel

```bash
target/release/moose-rs tui -i input.i [the options of a run]
```

The panel starts the solver as a child and shows the nonlinear residual history, the step sizes,
the latest postprocessor values, the console with a filter, and the contraction factor of a coupled
iteration. Keys: `s` stop after this step, `c` checkpoint, `/` filter, arrows scroll, `q` quit.
Commands are recorded in `input.audit.log`.

## Not there yet

The registry and queue of runs, the schema and field resources, the network interfaces (gRPC,
WebSocket), the web and desktop panel, a list of several runs in the terminal panel and changes of
controllable parameters from a panel (`SPECS.md` §19).
