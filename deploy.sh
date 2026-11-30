#!/bin/bash
set -e

# Manual deploy to GitHub Pages, as a fallback.
# Normal deploys happen through .github/workflows/deploy.yml on every push to main.
# Usage: ./deploy.sh
# Prerequisites:
#   1. Create a GitHub repo
#   2. Update REPO below with your repo URL
#   3. Enable GitHub Pages in repo settings (source: gh-pages branch)
#   4. Set `base` in vite.config.ts to '/repo-name/' for GitHub Pages subpath

REPO="git@github.com:leexgh/transcripts-compare.git"

cd "$(dirname "$0")"
# vite copies everything under public/ into dist/, including data/ -- no manual copy.
npm run build

cd dist
git init
git add -A
git commit -m "Deploy"
git push -f "$REPO" main:gh-pages

echo "Deployed! Site will be available at your GitHub Pages URL shortly."
