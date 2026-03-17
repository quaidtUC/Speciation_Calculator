#!/usr/bin/env python
"""Entry point: run the speciation model with default configuration."""

from speciation.config import DEFAULT_CONFIG
from speciation.runner import run_model

if __name__ == "__main__":
    run_model(DEFAULT_CONFIG)
