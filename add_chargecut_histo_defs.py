#!/usr/bin/env python3
"""Add histogram definitions used by the updated generate_gem_histos.h.

Run once from the mpd_gem_view_ssp repository root:
    python3 /path/to/add_chargecut_histo_defs.py

Only missing definitions are added. Existing histograms and binning are kept.
"""
from pathlib import Path
import re
import sys

p = Path('config/histo.conf')
if not p.is_file():
    sys.exit('ERROR: run this from the mpd_gem_view_ssp repository root; config/histo.conf not found.')

original = p.read_text()
lines = original.splitlines()

# Original histogram name prefixes to clone with '_chargecut' inserted
# before '_layerN' (including the template form ${NGEM}).
cluster_prefixes = {
    'h_raw_cluster_adc_x', 'h_raw_cluster_adc_y',
    'h_raw_cluster_sum_adc_x', 'h_raw_cluster_sum_adc_y',
    'h_raw_cluster_size_x', 'h_raw_cluster_size_y',
    'h_raw_cluster_pos_x', 'h_raw_cluster_pos_y',
    'h_raw_xstrip_adc', 'h_raw_ystrip_adc',
    'h_raw_xstrip_sum_adc', 'h_raw_ystrip_sum_adc',
    'h_raw_xstrip_maxtimebin', 'h_raw_ystrip_maxtimebin',
    'h_raw_strip_mean_time_x', 'h_raw_strip_mean_time_y',
    'h_raw_x_strip_adc_index', 'h_raw_y_strip_adc_index',
    'h_raw_x_cluster_multiplicity', 'h_raw_y_cluster_multiplicity',
}

# Accept only lines of the form: TH1F, name, title, ...
pattern = re.compile(r'^\s*(TH[12]F)\s*,\s*([^,]+?)\s*,\s*')

# Use currently defined names to make this script safe to rerun.
known = set()
for l in lines:
    match = pattern.match(l)
    if match:
        known.add(match.group(2).strip())

new_lines = []
found_source_prefixes = set()
for line in lines:
    match = pattern.match(line)
    if not match:
        continue
    name = match.group(2).strip()
    generated = None
    if '_layer' in name:
        prefix, suffix = name.rsplit('_layer', 1)
        if prefix in cluster_prefixes:
            generated = prefix + '_chargecut_layer' + suffix
            found_source_prefixes.add(prefix)
    if name == 'h_raw_charge_correlation_cut_layer${NGEM}':
        generated = 'h_raw_charge_correlation_unique_layer${NGEM}'

    if not generated or generated in known:
        continue

    # Duplicate exact ROOT type, binning, and axis labels from its source.
    # Change ONLY the name and title, leaving all numerical parameters intact.
    fields = line.split(',')
    if len(fields) < 5:
        continue
    fields[1] = ' ' + generated
    fields[2] = fields[2] + ' (charge selected)'
    new_lines.append(','.join(fields))
    known.add(generated)

missing = sorted(cluster_prefixes - found_source_prefixes)
if missing:
    print('WARNING: source definitions not found for:', ', '.join(missing))
    print('Check that you have the expected config/histo.conf; no missing templates were invented.')

if 'h_raw_charge_correlation_unique_layer${NGEM}' not in known:
    sys.exit('ERROR: h_raw_charge_correlation_cut_layer${NGEM} is not defined; please add that source histogram first.')

if new_lines:
    with p.open('a') as f:
        f.write('\n# Charge-selected histograms (added by add_chargecut_histo_defs.py)\n')
        for line in new_lines:
            f.write(line + '\n')

print(f'Added {len(new_lines)} new definitions to {p}.')
print('Re-running this script will not duplicate existing definitions.')

