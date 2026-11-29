"""Frozen scientific defaults; no user-home config or workflow dependency."""
import json
import logging
from pathlib import Path


def get_default_config():
    return json.loads(Path(__file__).with_name("default_config.json").read_text())


def set_logger():
    logging.basicConfig(level=logging.INFO, format="[%(levelname)s] %(message)s")
