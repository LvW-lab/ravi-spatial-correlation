#!/usr/bin/env bash
# =====================================================================
# setup_r_env.sh -- bootstrap the R environment for the GBM GWR pipeline
#
#   bash setup/setup_r_env.sh      (from the repository root)
#
# Idempotent: safe to re-run. It rewrites its own block in ~/.Rprofile and
# ~/.Renviron rather than appending to them.
# =====================================================================
set -euo pipefail

# ---------------------------------------------------------------------
# 1. R version
# ---------------------------------------------------------------------
# Seurat v5 and current tidyverse require R >= 4.2. Set R_MODULE to the name
# of your cluster's R module.
R_MODULE="${R_MODULE:-r/4.4}"

module purge 2>/dev/null || true
module load "$R_MODULE"

R_MAJOR_MINOR=$(Rscript -e 'cat(paste(R.version$major, sub("\\..*","",R.version$minor), sep="."))')
echo "R module: $R_MODULE  ->  $(R --version | head -1)"

# Hard guard. Do not let this proceed on an R too old for the dependencies.
if [ "$(printf '%s\n4.2\n' "$R_MAJOR_MINOR" | sort -V | head -1)" != "4.2" ]; then
  echo "ERROR: R $R_MAJOR_MINOR is too old. Seurat v5 and current tidyverse need >= 4.2." >&2
  echo "       Available here: $(module avail r 2>&1 | tr ' ' '\n' | grep -E '^r/' | tr '\n' ' ')" >&2
  exit 1
fi

# ---------------------------------------------------------------------
# 2. Personal library, versioned to match
# ---------------------------------------------------------------------
export R_LIBS_USER="$HOME/R/library/${R_MAJOR_MINOR}"
mkdir -p "$R_LIBS_USER"

# Rewrite (not append) the R_LIBS_USER line in ~/.Renviron.
touch "$HOME/.Renviron"
sed -i '/^R_LIBS_USER=/d' "$HOME/.Renviron"
echo "R_LIBS_USER=$R_LIBS_USER" >> "$HOME/.Renviron"
echo "library: $R_LIBS_USER"

# ---------------------------------------------------------------------
# 3. Binary CRAN mirror, matched to the actual distro
# ---------------------------------------------------------------------
# Ubuntu 24.04 = noble. Using the jammy path on noble either serves you
# binaries linked against the wrong libc/ABI or quietly falls back to source.
DISTRO="${DISTRO:-$(. /etc/os-release && echo "$VERSION_CODENAME")}"
echo "distro:  $DISTRO"

MARKER_START="# >>> gbm_gwr setup >>>"
MARKER_END="# <<< gbm_gwr setup <<<"
touch "$HOME/.Rprofile"
# Remove any previous block, including partial leftovers from earlier versions.
sed -i "/# >>> gbm_gwr setup >>>/,/# <<< gbm_gwr setup <<</d" "$HOME/.Rprofile"
sed -i '/packagemanager\.posit\.co/d; /HTTPUserAgent/d; /^ *paste(getRversion()/d' "$HOME/.Rprofile"

# NOTE: keep each option on ONE line so the line-based sed cleanup above can
# remove it cleanly on re-run.
cat >> "$HOME/.Rprofile" <<EOF
$MARKER_START
options(repos = c(CRAN = "https://packagemanager.posit.co/cran/__linux__/${DISTRO}/latest"))
options(HTTPUserAgent = sprintf("R/%s R (%s)", getRversion(), paste(getRversion(), R.version\$platform, R.version\$arch, R.version\$os)))
$MARKER_END
EOF

# Verify R still starts. A malformed .Rprofile makes every later error
# confusing, so catch it here rather than three commands from now.
if ! Rscript -e 'invisible(TRUE)' >/dev/null 2>&1; then
  echo "ERROR: R fails to start. Contents of ~/.Rprofile:" >&2
  cat -n "$HOME/.Rprofile" >&2
  exit 1
fi
echo "repo:    posit package manager / $DISTRO"

# ---------------------------------------------------------------------
# 4. System libraries
# ---------------------------------------------------------------------
# Check for gdal/geos/proj/hdf5 before a source compile fails 30 min in.
echo
echo "== system libraries needed by sf (GWmodel) and hdf5r =="
for tool in gdal-config geos-config proj h5cc; do
  if command -v "$tool" >/dev/null 2>&1; then
    echo "  [ ok ] $tool -> $(command -v "$tool")"
  else
    echo "  [ -- ] $tool not found"
  fi
done
ldconfig -p 2>/dev/null | grep -oE "lib(gdal|geos_c|proj|hdf5)\.so[^ ]*" | sort -u | sed 's/^/  found: /'
echo
echo "If gdal/geos/proj are missing, sf will not build and GWmodel will fail."
echo "Options, in order of least hassle:"
echo "  a) ask the admin for libgdal-dev libgeos-dev libproj-dev libudunits2-dev"
echo "  b) use conda instead (ships its own GDAL)"
echo "hdf5r is OPTIONAL: script 01 falls back to filtered_feature_bc_matrix/"
echo "directories automatically."
echo
read -r -p "Continue with package installation? [y/N] " ans
[ "$ans" = "y" ] || [ "$ans" = "Y" ] || { echo "stopped."; exit 0; }

# ---------------------------------------------------------------------
# 5. Install
# ---------------------------------------------------------------------
Rscript setup/install_packages.R

echo
echo "== done =="
echo "Verify:  module load $R_MODULE && Rscript R/00_check.R"
