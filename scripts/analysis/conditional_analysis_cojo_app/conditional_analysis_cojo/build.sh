#!/usr/bin/env bash
# =============================================================================
# Build helper for the conditional_analysis_cojo applet.
#
# Populates dnanexus/resources/usr/local/bin/ with:
#   - conditional_analysis_overall.R  (copied from repo root)
#   - gcta64                          (fetched from yanglab.westlake.edu.cn)
#   - plink                           (fetched from www.cog-genomics.org)
#
# Then runs `dx build` to upload the applet.
#
# Usage (run from repo root):
#   ./dnanexus/build.sh                      # build into current project
#   ./dnanexus/build.sh --destination /apps  # build to a specific folder
#
# Re-running is idempotent: binaries are only re-downloaded if missing.
# Rebuild from scratch: rm -rf dnanexus/resources/ then re-run.
# =============================================================================

set -euo pipefail

# Pinned versions. Bump deliberately, not casually.
GCTA_VERSION="1.94.1"
# Yang lab ships a statically-linked Linux binary directly (no zip wrapper).
# This is more reliable than the archive URL, which has been flaky.
GCTA_URL="https://github.com/jianyangqt/gcta/releases/download/v${GCTA_VERSION}/gcta-${GCTA_VERSION}-linux-x86_64-static"
GCTA_SHA256=""   # FILL IN after first download (script will print the value)

PLINK_BUILD="20231211"   # PLINK 1.9 stable build identifier
PLINK_URL="https://s3.amazonaws.com/plink1-assets/plink_linux_x86_64_${PLINK_BUILD}.zip"
PLINK_SHA256=""  # FILL IN after first download

# -----------------------------------------------------------------------------
# Resolve repo paths
# -----------------------------------------------------------------------------
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo_root="$(cd "${script_dir}/.." && pwd)"
applet_dir="${script_dir}"
resources_bin="${applet_dir}/resources/usr/local/bin"

mkdir -p "${resources_bin}"

# Tmp dir for downloads. Some systems (notably Biowulf) mount /tmp with
# noexec, which prevents us from test-running the GCTA binary right after
# download. Putting the tmp dir under the repo (typically on /data or /home,
# both exec-allowed) avoids that. TMPDIR override lets the user point this
# elsewhere (e.g. /lscratch/$SLURM_JOB_ID for SLURM jobs).
build_tmp_root="${TMPDIR:-${applet_dir}/.build_tmp}"
mkdir -p "${build_tmp_root}"

# -----------------------------------------------------------------------------
# Stage the R script
# -----------------------------------------------------------------------------
cp "${repo_root}/conditional_analysis_overall.R" "${resources_bin}/"
chmod +x "${resources_bin}/conditional_analysis_overall.R"
echo "Staged: conditional_analysis_overall.R"

# -----------------------------------------------------------------------------
# Verify checksum if pinned, otherwise warn
# -----------------------------------------------------------------------------
verify_or_warn() {
    local file="$1" expected="$2" tool="$3" expected_kind="$4"
    # expected_kind: "zip" or "elf"

    local file_type
    file_type="$(file "${file}")"

    case "${expected_kind}" in
        zip)
            if ! echo "${file_type}" | grep -qiE 'zip archive|java archive'; then
                _verify_fatal "${file}" "${tool}" "${file_type}" \
                    "downloaded file does not look like a zip archive"
            fi
            ;;
        elf)
            if ! echo "${file_type}" | grep -qiE 'ELF.*executable'; then
                _verify_fatal "${file}" "${tool}" "${file_type}" \
                    "downloaded file does not look like an ELF executable"
            fi
            ;;
        *)
            echo "FATAL: verify_or_warn: unknown expected_kind '${expected_kind}'"
            exit 1
            ;;
    esac

    if [ -z "${expected}" ]; then
        echo
        echo "  WARNING: SHA256 not pinned for ${tool}."
        echo "  Computed: $(sha256sum "${file}" | awk '{print $1}')"
        echo "  Paste that value into ${BASH_SOURCE[0]} as ${tool^^}_SHA256 and rerun."
        echo
        return 0
    fi
    local actual
    actual=$(sha256sum "${file}" | awk '{print $1}')
    if [ "${actual}" != "${expected}" ]; then
        echo "FATAL: ${tool} checksum mismatch."
        echo "  expected: ${expected}"
        echo "  got:      ${actual}"
        echo "  file:     ${file}"
        exit 1
    fi
    echo "Verified: ${tool} sha256 OK"
}

_verify_fatal() {
    local file="$1" tool="$2" file_type="$3" reason="$4"
    echo "FATAL: ${reason}."
    echo "  file:     ${file}"
    echo "  type:     ${file_type}"
    echo "  size:     $(stat -c%s "${file}") bytes"
    echo "  preview:"
    head -c 500 "${file}" | sed 's/^/    /'
    echo
    echo "  This usually means the download URL returned an HTML page"
    echo "  (a landing page or 404). Verify the URL in a browser, then"
    echo "  update ${tool^^}_URL in $(basename "${BASH_SOURCE[0]}")."
    exit 1
}

# -----------------------------------------------------------------------------
# Fetch GCTA (statically-linked Linux binary, not an archive)
# -----------------------------------------------------------------------------
if [ ! -x "${resources_bin}/gcta64" ]; then
    tmp=$(mktemp -d -p "${build_tmp_root}")
    echo "Fetching GCTA ${GCTA_VERSION}..."
    curl -sSL --fail "${GCTA_URL}" -o "${tmp}/gcta64" || {
        echo "FATAL: curl failed for ${GCTA_URL}"
        rm -rf "${tmp}"
        exit 1
    }
    verify_or_warn "${tmp}/gcta64" "${GCTA_SHA256}" "GCTA" "elf"
    cp "${tmp}/gcta64" "${resources_bin}/gcta64"
    chmod +x "${resources_bin}/gcta64"
    rm -rf "${tmp}"
    # We deliberately do NOT execute the binary here -- on systems with a
    # noexec /tmp (e.g. Biowulf), that fails even after chmod. The `file`
    # check inside verify_or_warn already confirmed it's a real ELF64
    # executable, which is enough for build-time validation. The applet
    # runtime check in conditional_analysis.sh will exercise it for real.
    echo "Installed: gcta64 (${GCTA_VERSION}, $(stat -c%s "${resources_bin}/gcta64") bytes)"
else
    echo "Reusing existing gcta64"
fi

# -----------------------------------------------------------------------------
# Fetch PLINK 1.9
# -----------------------------------------------------------------------------
if [ ! -x "${resources_bin}/plink" ]; then
    tmp=$(mktemp -d -p "${build_tmp_root}")
    echo "Fetching PLINK 1.9 build ${PLINK_BUILD}..."
    curl -sSL --fail "${PLINK_URL}" -o "${tmp}/plink.zip" || {
        echo "FATAL: curl failed for ${PLINK_URL}"
        rm -rf "${tmp}"
        exit 1
    }
    verify_or_warn "${tmp}/plink.zip" "${PLINK_SHA256}" "PLINK" "zip"
    unzip -q "${tmp}/plink.zip" -d "${tmp}/plink_unpack"
    cp "${tmp}/plink_unpack/plink" "${resources_bin}/plink"
    chmod +x "${resources_bin}/plink"
    rm -rf "${tmp}"
    echo "Installed: plink (${PLINK_BUILD}, $(stat -c%s "${resources_bin}/plink") bytes)"
else
    echo "Reusing existing plink"
fi

# -----------------------------------------------------------------------------
# Build the applet
# -----------------------------------------------------------------------------
echo
echo "Running dx build..."
cd "${applet_dir}"
dx build "$@"
