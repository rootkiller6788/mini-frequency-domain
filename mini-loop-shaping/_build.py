#!/usr/bin/env python3
"""Build all files for mini-loop-shaping module."""

import os, sys

BASE = os.path.dirname(os.path.abspath(__file__))
TOTAL = [0]

def W(relpath, content):
    """Write file and count lines."""
    full = os.path.join(BASE, relpath)
    os.makedirs(os.path.dirname(full), exist_ok=True)
    with open(full, "w", encoding="utf-8") as f:
        f.write(content)
    n = content.count("\n")
    TOTAL[0] += n
    print(f"  {relpath}: {n} lines")
    return n

def main():
