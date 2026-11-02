"""Fetch the locked SOFA release and dependency branches without patching them."""

import json
from pathlib import Path
import subprocess

PLUGIN = Path(__file__).resolve().parents[1]
WORKSPACE = PLUGIN.parents[1]


def git(path, *args):
    return subprocess.check_output(["git", "-C", str(path), *args], text=True).strip()


def main():
    lock = json.loads((PLUGIN / "upstream-lock.json").read_text())
    for repo in lock["repositories"]:
        destination = WORKSPACE / repo["path"]
        if destination.exists():
            if git(destination, "status", "--porcelain"):
                raise RuntimeError(f"Refusing to change dirty checkout: {destination}")
            if git(destination, "rev-parse", "HEAD") != repo["commit"]:
                raise RuntimeError(
                    f"Existing checkout does not match lock: {destination}"
                )
        else:
            destination.parent.mkdir(parents=True, exist_ok=True)
            reference = repo.get("tag", repo.get("branch"))
            subprocess.run(
                [
                    "git",
                    "clone",
                    "--depth",
                    "1",
                    "--branch",
                    reference,
                    repo["url"],
                    str(destination),
                ],
                check=True,
            )
            if git(destination, "rev-parse", "HEAD") != repo["commit"]:
                subprocess.run(
                    [
                        "git",
                        "-C",
                        str(destination),
                        "fetch",
                        "--depth",
                        "1",
                        "origin",
                        repo["commit"],
                    ],
                    check=True,
                )
                subprocess.run(
                    [
                        "git",
                        "-C",
                        str(destination),
                        "checkout",
                        "--detach",
                        repo["commit"],
                    ],
                    check=True,
                )
        if git(destination, "rev-parse", "HEAD") != repo["commit"]:
            raise RuntimeError(f"Unexpected upstream revision: {destination}")
        print(repo["name"], repo["commit"])


if __name__ == "__main__":
    main()
