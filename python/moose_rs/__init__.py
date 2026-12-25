# This file is part of moose-rs. Copyright (C) 2026 Gaussian R&D Team.
# Licensed under LGPL 2.1, see LICENSE.
"""Client of the moose-rs service (``moose-rs serve``, docs/SERVICE.md).

The package is plain Python on the standard library. It talks to the service over HTTP on the
loopback address; the solver stays the program ``moose-rs``.

    import moose_rs

    with moose_rs.Service.start(".") as service:
        run = service.run("examples/heat_block.i")
        for event in run.events():
            if event["kind"] == "step":
                print(event["step"], event["time"])
        table = run.csv("heat_block_out.csv")
        print(table["T_max"][-1])
"""

from .client import Refused, Run, Service, ServiceError, find_solver, read_csv

__version__ = "0.1.0"
__all__ = ["Refused", "Run", "Service", "ServiceError", "find_solver", "read_csv"]
