"""Allow running `python -m causalsurv`."""

from .cli import main

if __name__ == "__main__":
    raise SystemExit(main())
