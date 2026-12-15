"""Report open pull request stacks without mutating branches."""

import json
import subprocess
from collections import Counter
from dataclasses import dataclass


@dataclass
class Pull:
    number: int
    baseRefName: str
    headRefName: str
    isCrossRepository: bool
    isDraft: bool
    mergeable: str
    mergeStateStatus: str
    statusCheckRollup: list[dict[str, str]]


def checks(pr: Pull) -> str:
    states = {c.get("conclusion") or c.get("state") for c in pr.statusCheckRollup}
    if states.intersection(
        {
            "FAILURE",
            "ERROR",
            "TIMED_OUT",
            "CANCELLED",
            "ACTION_REQUIRED",
            "STALE",
            "STARTUP_FAILURE",
        }
    ):
        return "failed"
    if states.difference({"SUCCESS", "SKIPPED", "NEUTRAL"}):
        return "pending"
    return "passed" if "SUCCESS" in states else "none"


def report(pulls: list[Pull], root: str) -> list[str]:
    local = [p for p in pulls if not p.isCrossRepository]
    counts = Counter(p.headRefName for p in local)
    heads = {p.headRefName: p for p in local if counts[p.headRefName] == 1}
    rows: list[tuple[int, int, str]] = []
    for pr in pulls:
        current = pr
        seen = {pr.number}
        parent = heads.get(pr.baseRefName)
        base = root if pr.baseRefName == root else (f"#{parent.number}" if parent else "?")
        status = "wait"
        depth = 0
        while current.baseRefName != root:
            ancestor = heads.get(current.baseRefName)
            if not ancestor or ancestor.number in seen:
                status = "missing" if not ancestor else "cycle"
                depth = len(pulls)
                break
            seen.add(ancestor.number)
            current = ancestor
            depth += 1
        ci = checks(pr)
        if depth == 0:
            status = "review"
            if (
                not pr.isDraft
                and pr.mergeable == "MERGEABLE"
                and pr.mergeStateStatus == "CLEAN"
                and ci == "passed"
            ):
                status = "candidate"
        order = "-" if depth == len(pulls) else str(depth + 1)
        rows.append(
            (
                depth,
                pr.number,
                (
                    f"{order}\t#{pr.number}\t{base}\t{pr.isDraft}\t{pr.mergeable}\t"
                    f"{pr.mergeStateStatus}\t{ci}\t{status}"
                ),
            )
        )
    return [row for _, _, row in sorted(rows)]


def main() -> None:
    root = subprocess.check_output(
        ["gh", "repo", "view", "--json", "defaultBranchRef", "--jq", ".defaultBranchRef.name"],
        encoding="utf-8",
    ).strip()
    data = subprocess.check_output(
        [
            "gh",
            "pr",
            "list",
            "--state",
            "open",
            "--limit",
            "1000",
            "--json",
            ",".join(Pull.__annotations__),
        ]
    )
    pulls = [Pull(**item) for item in json.loads(data)]
    if not root or len(pulls) >= 1000:
        raise SystemExit("Incomplete branch or PR data")
    print("order\tPR\tparent\tdraft\tmergeable\tstate\tCI\tstatus")
    for line in report(pulls, root):
        print(line)


if __name__ == "__main__":
    main()
