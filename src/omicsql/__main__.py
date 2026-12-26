"""Allow running omicsql via `python -m omicsql`."""

from omicsql.cli import main

if __name__ == "__main__":
    raise SystemExit(main())
