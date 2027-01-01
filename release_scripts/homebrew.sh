#!/bin/bash
# Updates url and sha256 of jabs-cli.rb in a local clone of the Homebrew tap to a released (pushed) tag.
# Usage: ./homebrew.sh [tag [tap directory]], asks for anything not given. Run after the tag is pushed.
cd "$(dirname "$0")/.." || exit 1
repo="JYU-IBA/jabs"
tap_url="git@github.com:JYU-IBA/homebrew-iba.git"
formula="jabs-cli.rb"

ask() { # ask "question" default: answer in $reply
    read -r -p "$1 [$2]: " reply
    reply="${reply:-$2}"
}
yes() { # yes "question": true if answered y
    read -r -p "$1 [y/N]: " reply
    [[ "$reply" == [Yy]* ]]
}

tag="$1"
if [ -z "$tag" ]; then
    ask "Tag" "v$(tr -d '[:space:]' < version.txt)"
    tag="$reply"
fi
if ! git ls-remote --exit-code --tags origin "refs/tags/$tag" > /dev/null; then
    echo "Tag $tag is not on GitHub (origin). Push it first: git push origin $tag"
    exit 1
fi

tap="$2"
if [ -z "$tap" ]; then
    ask "Local clone of the tap" "$(cd .. && pwd)/homebrew-iba"
    tap="$reply"
fi
if [ ! -d "$tap/.git" ]; then
    if yes "$tap is not a git repository. Clone $tap_url there?"; then
        git clone "$tap_url" "$tap" || exit 1
    else
        echo "No tap, nothing done."
        exit 1
    fi
fi
if [ -n "$(git -C "$tap" status --porcelain)" ]; then
    echo "The tap has uncommitted changes, clean up first:"
    git -C "$tap" status --short
    exit 1
fi
if yes "Pull the latest tap from GitHub first?"; then
    git -C "$tap" pull --ff-only || exit 1
fi
if [ ! -f "$tap/$formula" ]; then
    echo "$tap/$formula does not exist. Add the formula to the tap first."
    exit 1
fi

url="https://github.com/$repo/archive/refs/tags/$tag.tar.gz"
echo "Downloading $url"
sha=$(curl -fsSL "$url" | shasum -a 256 | cut -d ' ' -f 1)
if [ "${PIPESTATUS[0]}" -ne 0 ] || [ -z "$sha" ]; then
    echo "Download failed."
    exit 1
fi
echo "sha256 $sha"

tmp=$(mktemp) || exit 1
awk -v url="$url" -v sha="$sha" '
    /^  url "/ && !u { print "  url \"" url "\""; u = 1; next }
    /^  sha256 "/ && !s { print "  sha256 \"" sha "\""; s = 1; next }
    { print }
    END { if(!u || !s) exit 1 }' "$tap/$formula" > "$tmp"
if [ $? -ne 0 ]; then
    echo "$formula has no url or sha256 line (two spaces of indentation expected)."
    rm -f "$tmp"
    exit 1
fi
if cmp -s "$tmp" "$tap/$formula"; then
    echo "$formula is already at $tag."
    rm -f "$tmp"
    exit 0
fi
cat "$tmp" > "$tap/$formula"
rm -f "$tmp"
git -C "$tap" --no-pager diff
if ! yes "Commit?"; then
    echo "Not committed, the change is in $tap/$formula."
    exit 0
fi
git -C "$tap" commit -q -m "jabs-cli ${tag#v}" "$formula" || exit 1
if yes "Push to GitHub?"; then
    git -C "$tap" push
else
    echo "Committed, not pushed (git -C \"$tap\" push)."
fi
