"""Run resumable pre-assessment jobs in a documented order for one dataset."""

import argparse
import subprocess
import sys

from common import HERE, OUT
from context import TASKS


def stages(name):
    base = OUT / name
    if name != "yelp":
        yield ("external_fit.py", name)
        yield ("extra_reference.py", name)
        if not (base / "background.json").exists():
            yield ("calibration.py", name, "degree")
    yield ("calibration.py", name, "slopes")
    yield ("supplement.py", name, "extra")
    yield ("supplement.py", name, "restore")
    yield ("supplement.py", name, "gates")
    yield ("boundary.py", name)
    if not (base / "identity.csv").exists():
        yield ("identity.py", name)
    if not (base / "chosen-graphs.json").exists():
        yield ("competitors.py", name, "graphs")
    if not (base / "chosen-ease.json").exists():
        yield ("competitors.py", name, "ease")
    for kind in ("ease", "walk", "degree", "group"):
        yield ("pivot_calibration.py", name, kind)


def step_name(command):
    script = command[0].removesuffix(".py")
    if script == "competitors":
        return "whole-" + command[2]
    if script == "calibration" and command[2] == "degree":
        return "background"
    return command[2] if len(command) == 3 else script


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("platform", choices=TASKS)
    parser.add_argument(
        "--steps", nargs="+", help="Optional explicit ordered subset, e.g. restore gates boundary"
    )
    args = parser.parse_args()
    if args.steps:
        jobs = {step_name(command): command for command in stages(args.platform)}
        commands = [jobs[key] for key in args.steps]
    else:
        commands = stages(args.platform)
    for cmd in commands:
        print("Launch", *cmd, flush=True)
        subprocess.run([sys.executable, "-u", str(HERE / cmd[0]), *cmd[1:]], check=True)


if __name__ == "__main__":
    main()
