import os
import sys
from .cli import main

try:
    main()
except (RuntimeError, ValueError, FileExistsError) as exc:
    # A stop is an expected, recorded outcome (see `status`); the trace is for debugging only.
    if os.environ.get("YG_DEBUG"):
        raise
    message = str(exc)
    if isinstance(exc, FileExistsError) and "controller.lock" in message:
        message = ("another controller run is active, or an interrupted run left runtime/control/controller.lock; "
                   "make sure no run is active, delete that file and start again")
    print("Stopped (%s): %s" % (type(exc).__name__, message), file=sys.stderr)
    sys.exit(1)
