#!/usr/bin/env bash
#
# run_mitofinder.sh <mitofinder command> [MitoFinder arguments...]
#
# Runs MitoFinder. If the installation is complete (install.sh.ok and
# Mitofinder.config next to the script, as in the official image), it is
# called directly.
#
# The bioconda build (e.g. the Seqera container) copies only the scripts into
# <prefix>/bin, without install.sh.ok, Mitofinder.config or MiTFi, so MitoFinder
# aborts at startup. In that case a local copy is set up in the task directory:
#   - the mitofinder script and its helper scripts are copied (real copies, not
#     symlinks, because MitoFinder and its helpers locate Mitofinder.config via
#     their own path and Python resolves symlinks when running a script)
#   - install.sh.ok is created
#   - Mitofinder.config points all tool folders to the folder holding the tools
# MiTFi is not part of the bioconda build, so '-t mitfi' is refused there.

set -euo pipefail

mf_cmd=${1:?usage: run_mitofinder.sh <mitofinder command> [args...]}
shift

mf_path=$(command -v "$mf_cmd") || { echo "ERROR: '$mf_cmd' not found in PATH" >&2; exit 1; }
mf_dir=$(dirname "$(readlink -f "$mf_path")")

if [[ -e "$mf_dir/install.sh.ok" && -e "$mf_dir/Mitofinder.config" ]]; then
    exec "$mf_path" "$@"
fi

echo "MitoFinder installation in $mf_dir is incomplete (bioconda build); running a patched local copy" >&2

# MiTFi is required for the default tRNA annotator, but missing from bioconda builds
trna=mitfi
args=("$@")
for ((i = 0; i < ${#args[@]}; i++)); do
    if [[ "${args[i]}" == "-t" || "${args[i]}" == "--tRNA-annotation" ]]; then
        trna=${args[i + 1]:-}
    fi
done
if [[ "${trna,,}" == "mitfi" && ! -e "$mf_dir/mitfi/mitfi.jar" ]]; then
    echo "ERROR: MiTFi is not available in this MitoFinder installation. Use --trna_annotator arwen or trnascan, or another MitoFinder container." >&2
    exit 1
fi

local_dir="$PWD/.mitofinder_local"
mkdir -p "$local_dir"
cp "$mf_dir/$(basename "$(readlink -f "$mf_path")")" "$local_dir/mitofinder"
for helper in circularizationCheck.py export_mitochondrial_contigs.py extract_genes.py \
              extract_seq.py FirstBuildChecker.py genbankOutput.py geneChecker_fasta_gaps.py \
              geneChecker_fasta.py geneChecker.py rename_fasta_seqID.py runIDBA.py \
              runMegahit.py runMetaspades.py sort_gff.py tRNAscanChecker.py; do
    if [[ -e "$mf_dir/$helper" ]]; then
        cp "$mf_dir/$helper" "$local_dir/"
    fi
done
chmod +x "$local_dir"/mitofinder "$local_dir"/*.py
touch "$local_dir/install.sh.ok"

tool_dir="$mf_dir/"
cat > "$local_dir/Mitofinder.config" <<EOF
megahitfolder = ${tool_dir}
arwenfolder = ${tool_dir}
blastfolder = ${tool_dir}
idbafolder = ${tool_dir}
metaspadesfolder = ${tool_dir}
trnascanfolder = ${tool_dir}
mitfifolder = ${tool_dir}mitfi/
EOF

# The bioconda/Seqera image also lacks gzip, which MEGAHIT needs to read .gz
# input. Provide a minimal Python stand-in (gzip [-c] [-d] [-f] [file...]) on PATH.
if ! command -v gzip >/dev/null 2>&1; then
    py=$(command -v python3 || command -v python)
    mkdir -p "$local_dir/shims"
    cat > "$local_dir/shims/gzip" <<EOF
#!${py}
import gzip, shutil, sys
flags = "".join(a[1:] for a in sys.argv[1:] if a.startswith("-") and a != "-")
files = [a for a in sys.argv[1:] if not a.startswith("-") or a == "-"] or ["-"]
out = getattr(sys.stdout, "buffer", sys.stdout)
stdin = getattr(sys.stdin, "buffer", sys.stdin)
for f in files:
    if "d" in flags:
        src = gzip.GzipFile(fileobj=stdin) if f == "-" else gzip.open(f, "rb")
        shutil.copyfileobj(src, out, 1 << 20)
    else:
        dst = gzip.GzipFile(fileobj=out, mode="wb")
        src = stdin if f == "-" else open(f, "rb")
        shutil.copyfileobj(src, dst, 1 << 20)
        dst.close()
EOF
    chmod +x "$local_dir/shims/gzip"
    export PATH="$local_dir/shims:$PATH"
    echo "gzip not found in the container; using a Python stand-in" >&2
fi

status=0
"$local_dir/mitofinder" "$@" || status=$?
rm -rf "$local_dir"
exit $status
