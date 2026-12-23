#!/bin/sh
# usage: fetch.sh "Ti I" out.csv    (200 to 2,000 nm only)
s=$(echo "$1" | tr ' ' '+')
U="https://physics.nist.gov/cgi-bin/ASD/lines1.pl?spectra=$s&limits_type=0&low_w=200&upp_w=2000&unit=1&submit=Retrieve+Data&de=0&format=2&line_out=0&remove_js=on&en_unit=0&output=0&bibrefs=1&page_size=15&show_obs_wl=1&show_calc_wl=1&show_wn=1&unc_out=1&order_out=0&max_low_enrg=&show_av=2&max_upp_enrg=&tsb_value=0&min_str=&A_out=0&intens_out=on&max_str=&allowed_out=1&forbid_out=1&min_accur=&min_intens=&conf_out=on&term_out=on&enrg_out=on&J_out=on"
for t in 1 2 3; do curl -s -m 100 -o "$2" "$U" && head -c 200 "$2" | grep -q wl_ && exit 0; sleep 4; done
echo "failed: $1"
