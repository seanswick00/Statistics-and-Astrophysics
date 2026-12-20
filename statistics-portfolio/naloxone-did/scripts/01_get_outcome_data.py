"""
Step 1: download and build the outcome data (state-by-year overdose death rates).

Sources
  * NCHS "Drug Poisoning Mortality by State: United States" (data.cdc.gov, dataset xbxb-epbu),
    1999-2016, all drug poisoning deaths. Used to validate the KFF series and for state populations
    (population weights in the backup analysis).
  * KFF State Health Facts, "Opioid Overdose Death Rates and All Drug Overdose Death Rates per
    100,000 Population (Age-Adjusted)", 1999-2024, compiled from CDC WONDER Multiple Cause of Death
    files. Opioid deaths = drug-overdose underlying cause (X40-X44, X60-X64, X85, Y10-Y14) with an
    opioid multiple-cause code (T40.0-T40.4, T40.6). The page embeds its data tables as JSON.

Outputs
  data/raw/nchs_state_drug.csv, data/raw/kff.html, data/raw/kff_state_opioid_raw.csv
  data/clean/state_year_drug_deaths_1999_2016.csv
  data/clean/state_year_opioid_rates_1999_2024.csv

Run from the project root:  python3 scripts/01_get_outcome_data.py
"""
import json, re, urllib.request
import numpy as np, pandas as pd

UA = {'User-Agent': 'Mozilla/5.0 (research script)'}

def fetch(url, path):
    req = urllib.request.Request(url, headers=UA)
    with urllib.request.urlopen(req, timeout=180) as r, open(path, 'wb') as f:
        f.write(r.read())

# ---- NCHS drug poisoning mortality by state (1999-2016) -----------------------------------
fetch('https://data.cdc.gov/resource/xbxb-epbu.csv?$limit=200000', 'data/raw/nchs_state_drug.csv')
n = pd.read_csv('data/raw/nchs_state_drug.csv')
n = n[(n.sex == 'Both Sexes') & (n.age_group == 'All Ages') &
      (n.race_and_hispanic_origin == 'All Races-All Origins') & (n.state != 'United States')]
n = n[['state', 'year', 'deaths', 'population', 'crude_death_rate', 'age_adjusted_rate']] \
      .sort_values(['state', 'year'])
n.to_csv('data/clean/state_year_drug_deaths_1999_2016.csv', index=False)
print('NCHS panel:', n.shape, n.state.nunique(), 'units,', n.year.min(), '-', n.year.max())

# ---- KFF opioid and all-drug overdose death rates (1999-2024) -----------------------------
fetch('https://www.kff.org/state-health-policy-data/state-indicator/opioid-overdose-death-rates/',
      'data/raw/kff.html')
html = open('data/raw/kff.html', encoding='utf8', errors='ignore').read()
i = html.find('"gdocsObject":')
obj, _ = json.JSONDecoder().raw_decode(html[i + len('"gdocsObject":'):])
rows = []
for timeframe, table in obj:
    if not re.fullmatch(r'\d{4}', str(timeframe)):
        continue                                  # skip the Notes / Sources tables
    for r in table[2:]:                           # first two rows are headers
        rows.append((r[0], int(timeframe), r[1], r[2]))
k = pd.DataFrame(rows, columns=['state', 'year', 'opioid_rate_raw', 'alldrug_rate_raw'])
k.to_csv('data/raw/kff_state_opioid_raw.csv', index=False)

k['opioid_rate'] = pd.to_numeric(k.opioid_rate_raw, errors='coerce')   # 'NR' = suppressed (<20 deaths)
k['alldrug_rate'] = pd.to_numeric(k.alldrug_rate_raw, errors='coerce')
k['opioid_flag'] = np.where(k.opioid_rate.isna(), k.opioid_rate_raw, '')
k = k[k.state != 'United States'][['state', 'year', 'opioid_rate', 'alldrug_rate', 'opioid_flag']] \
      .sort_values(['state', 'year'])
k.to_csv('data/clean/state_year_opioid_rates_1999_2024.csv', index=False)
print('KFF panel:', k.shape, k.state.nunique(), 'units,', k.year.min(), '-', k.year.max(),
      '| suppressed opioid cells:', int(k.opioid_rate.isna().sum()))

# ---- validation: KFF all-drug rates vs NCHS age-adjusted rates ----------------------------
m = n.merge(k, on=['state', 'year'])
d = (m.age_adjusted_rate - m.alldrug_rate).abs()
print(f'Validation vs NCHS: {len(m)} state-years, max abs difference {d.max():.3f} (rounding only)')
