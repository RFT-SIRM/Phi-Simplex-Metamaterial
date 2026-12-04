#!/usr/bin/env bash
# Run AFTER extracting the research ZIP over the clean target repository.
# This script validates, commits, pushes, opens a PR, waits for CI, and merges only
# when GitHub reports green checks and a CLEAN merge state.
set -euo pipefail

REPO="$HOME/Downloads/Phi-Simplex-Metamaterial"
BASE_SHA="64a03720a7eaf4a3a881b86d76507f07a05fa2b2"
REMOTE="https://github.com/RFT-SIRM/Phi-Simplex-Metamaterial.git"
BRANCH="research/theorem-to-phi-bridge-20261204"

fail() { echo "STOP: $*" >&2; exit 1; }

[[ -d "$REPO/.git" ]] || fail "repository not found at $REPO"
command -v gh >/dev/null 2>&1 || fail "GitHub CLI (gh) is not installed"
[[ -f "$REPO/CHECKSUMS.sha256" ]] || fail "extract the research ZIP into $REPO first"

cd "$REPO"
[[ "$(git remote get-url origin)" == "$REMOTE" ]] || fail "unexpected origin remote"
[[ "$(git branch --show-current)" == "main" ]] || fail "switch to main before running this script"
[[ "$(git rev-parse HEAD)" == "$BASE_SHA" ]] || fail "main is not at the expected base commit"
[[ -z "$(git diff --name-only)" ]] || fail "a tracked file was modified"
[[ -z "$(git diff --cached --name-only)" ]] || fail "the index is not empty"
[[ -f LICENSE && -f PATENT.md ]] || fail "existing LICENSE or PATENT.md is missing"
gh auth status >/dev/null 2>&1 || fail "gh is not authenticated in this terminal"
! git show-ref --verify --quiet "refs/heads/$BRANCH" || fail "branch $BRANCH already exists"

# Ensure the only untracked paths are exactly the files supplied in the ZIP.
EXPECTED_UNTRACKED="$( { awk '{print $2}' CHECKSUMS.sha256 | sed 's#^\./##'; echo CHECKSUMS.sha256; } | sort )"
ACTUAL_UNTRACKED="$(git ls-files --others --exclude-standard | sort)"
[[ "$ACTUAL_UNTRACKED" == "$EXPECTED_UNTRACKED" ]] || fail "untracked files differ from the package archive"

# Confirm that the two legal baseline files still match the current main commit.
git diff --quiet HEAD -- LICENSE PATENT.md || fail "LICENSE or PATENT.md differs from the published baseline"

 echo "=== Verify current remote base ==="
git fetch origin main
git show-ref --verify --quiet refs/remotes/origin/main || fail "origin/main is unavailable"
[[ "$(git rev-parse origin/main)" == "$BASE_SHA" ]] || fail "origin/main advanced; review and rebase before publishing"
if git ls-remote --exit-code --heads origin "$BRANCH" >/dev/null 2>&1; then
  fail "remote branch $BRANCH already exists"
fi

LICENSE_BEFORE="$(shasum -a 256 LICENSE | awk '{print $1}')"
PATENT_BEFORE="$(shasum -a 256 PATENT.md | awk '{print $1}')"

shasum -a 256 -c CHECKSUMS.sha256

# Isolated Python environment; it is ignored by .gitignore.
python3 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1

echo "=== Create research branch ==="
git switch -c "$BRANCH"

echo "=== Reproduce theorem and Schur calculations ==="
python3 scripts/extended_theorem_checks.py
python3 scripts/run_all.py

echo "=== Run expanded design search ==="
python3 scripts/extended_spectral_sweep.py
python3 scripts/optimize_face_phase_codes.py

echo "=== Validate the two independent test partitions ==="
bash scripts/validate.sh base
bash scripts/validate.sh h6
python3 scripts/verify_package.py

[[ "$(shasum -a 256 LICENSE | awk '{print $1}')" == "$LICENSE_BEFORE" ]] || fail "LICENSE changed during research work"
[[ "$(shasum -a 256 PATENT.md | awk '{print $1}')" == "$PATENT_BEFORE" ]] || fail "PATENT.md changed during research work"

echo "=== Review and stage ==="
git diff --check
git add -A
if git diff --cached --name-only | grep -Eq '^(LICENSE|PATENT\.md)$'; then
  fail "legal baseline files unexpectedly staged"
fi
if git diff --cached --name-status | grep -q '^D'; then
  fail "unexpected file deletion is staged"
fi
git diff --cached --stat

echo "=== Commit and push research branch ==="
git commit -m "feat: add theorem-driven matrix Schur resonator research"
git push -u origin "$BRANCH"

echo "=== Create pull request ==="
PR_URL="$(gh pr create --base main --head "$BRANCH" \
  --title "Theorem-driven SU(2) matrix Schur and SG3/Phi resonator model" \
  --body-file PR_DESCRIPTION.md)"
echo "PR: $PR_URL"

echo "=== Wait for GitHub checks ==="
gh pr checks "$PR_URL" --watch

echo "=== Inspect PR metadata and change summary ==="
gh pr view "$PR_URL" --json url,state,mergeStateStatus,reviewDecision,statusCheckRollup
git fetch origin main
git diff --check "origin/main...HEAD"
git diff --stat "origin/main...HEAD"
MERGE_STATE="$(gh pr view "$PR_URL" --json mergeStateStatus --jq .mergeStateStatus)"
[[ "$MERGE_STATE" == "CLEAN" ]] || fail "PR merge state is $MERGE_STATE, not CLEAN; no merge performed"

# gh pr checks --watch exits nonzero if any required check fails; only then is merge attempted.
echo "=== Merge verified PR ==="
gh pr merge "$PR_URL" --squash --delete-branch

echo "=== Verify main after merge ==="
git switch main
git pull --ff-only origin main
git status --short --branch
git log -1 --oneline

echo "PUBLISH / PR / MERGE FLOW COMPLETED"
