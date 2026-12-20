#!/usr/bin/env bash
set -euo pipefail

DEST="${1:-${METISSE_BRIDGE_HYDROGEN_DIR:-/Volumes/Crucial X9/POSPE_hexa_METISSE_grids/MIST_v1_multiZ/Hydrogen}}"
BASE_URL="https://waps.cfa.harvard.edu/MIST/data/tarballs_v1.2"
CURL_OPTS=${MIST_CURL_OPTS:--k}

mkdir -p "${DEST}"
cd "${DEST}"

cat > format_mist.dat <<'EOF'

&format_controls
    
    read_eep_files = .true.

    !EEPS
    PreMS_EEP = 1
    ZAMS_EEP = 202
    IAMS_EEP = 353
    TAMS_EEP = 454
    BGB_EEP = -1
    cHeIgnition_EEP = 605
    cHeBurn_EEP = 631
    TA_cHeB_EEP = 707

    TPAGB_EEP = 808
    cCBurn_EEP = 808
    post_AGB_EEP = 1409

    Initial_EEP = 202
    Final_EEP = 1409
    

    fix_track = .true.
    
    low_mass_final_eep = 808
    high_mass_final_eep = 808

    age_colname = 'star_age'
    mass_colname = 'star_mass'

    log_L_colname = 'log_L'
 
    log_R_colname = 'log_R'
    
    he_core_mass = 'he_core_mass'
    co_core_mass = 'c_core_mass'

    log_T_colname = 'log_Teff'

    log_Tc = 'log_center_T'
    He4_mass_frac = 'center_he4'
    c12_mass_frac = 'center_c12'
    o16_mass_frac = 'center_o16'

/
EOF

write_metallicity_file() {
  local filename="$1"
  local dirname="$2"
  local zvalue="$3"
  cat > "${filename}" <<EOF
! Make sure to ADD a new line at the end (after / symbol)

&metallicity_controls

    eep_tracks_dir = './${dirname}'

    Z_files = ${zvalue}

    format_file = './format_mist.dat'

/
EOF
}

download_and_extract() {
  local tag="$1"
  local dirname="MIST_v1.2_feh_${tag}_afe_p0.0_vvcrit0.0_EEPS"
  local archive="${dirname}.txz"
  local url="${BASE_URL}/${archive}"

  if [[ ! -f "${archive}" ]]; then
    echo "Downloading ${url}"
    # shellcheck disable=SC2086
    curl ${CURL_OPTS} -L --fail --continue-at - --retry 3 --retry-delay 5 -o "${archive}" "${url}"
  fi
  if [[ ! -d "${dirname}" ]]; then
    echo "Extracting ${archive}"
    tar -xf "${archive}"
  fi
}

download_and_extract m0.50
download_and_extract m0.25
download_and_extract p0.00
download_and_extract p0.25
download_and_extract p0.50

write_metallicity_file Z0p0045175_MIST_metallicity.in MIST_v1.2_feh_m0.50_afe_p0.0_vvcrit0.0_EEPS 0.00451753
write_metallicity_file Z0p0080334_MIST_metallicity.in MIST_v1.2_feh_m0.25_afe_p0.0_vvcrit0.0_EEPS 0.00803343
write_metallicity_file Z0p0142857_MIST_metallicity.in MIST_v1.2_feh_p0.00_afe_p0.0_vvcrit0.0_EEPS 0.0142857
write_metallicity_file Z0p0254039_MIST_metallicity.in MIST_v1.2_feh_p0.25_afe_p0.0_vvcrit0.0_EEPS 0.0254039
write_metallicity_file Z0p0451753_MIST_metallicity.in MIST_v1.2_feh_p0.50_afe_p0.0_vvcrit0.0_EEPS 0.0451753

find "${DEST}" -name '._*' -type f -delete

echo "MIST hydrogen grid ready: ${DEST}"
