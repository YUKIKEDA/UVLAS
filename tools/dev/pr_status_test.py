"""Exercise branch dependencies and conservative candidate selection."""

import unittest

from tools.dev.pr_status import Pull, checks, report


def pull(n: int, base: str = "main") -> Pull:
    return Pull(n, base, str(n), False, False, "MERGEABLE", "CLEAN", [{"conclusion": "SUCCESS"}])


class StatusTest(unittest.TestCase):
    def test_order(self) -> None:
        rows = report([pull(3, "2"), pull(2, "1"), pull(1)], "main")
        self.assertTrue(rows[0].endswith("candidate"))
        self.assertTrue(rows[1].startswith("2\t#2\t#1\t"))
        self.assertTrue(rows[2].startswith("3\t#3\t#2\t"))
        self.assertTrue(rows[2].endswith("wait"))

    def test_unknown_and_cycle(self) -> None:
        fork = pull(1)
        fork.isCrossRepository = True
        rows = report([fork, pull(2, "1"), pull(3, "4"), pull(4, "3")], "main")
        self.assertTrue(rows[1].endswith("missing"))
        self.assertTrue(all(row.endswith("cycle") for row in rows[2:]))

    def test_ambiguous_parent(self) -> None:
        duplicate = pull(2, "other")
        duplicate.headRefName = "1"
        rows = report([pull(1), duplicate, pull(3, "1")], "main")
        self.assertTrue(rows[-1].endswith("missing"))

    def test_blockers(self) -> None:
        prs = [pull(i) for i in range(5)]
        prs[0].isDraft = True
        prs[1].mergeable = "CONFLICTING"
        prs[2].mergeStateStatus = "BLOCKED"
        prs[3].statusCheckRollup = [{"conclusion": "SKIPPED"}]
        prs[4].statusCheckRollup = [{"status": "QUEUED"}]
        self.assertTrue(all(row.endswith("review") for row in report(prs, "main")))
        self.assertEqual(checks(prs[4]), "pending")
        prs[4].statusCheckRollup.append({"state": "FAILURE"})
        self.assertEqual(checks(prs[4]), "failed")
