"""
Step 2: download the naloxone law data and build the treatment variables.

Source
  PDAPS (Prescription Drug Abuse Policy System), "Naloxone Overdose Prevention Laws",
  Center for Public Health Law Research, Temple University. 50 states + DC, Jan 2001 - Jan 2022.
  https://pdaps.org/datasets/laws-regulating-administration-of-naloxone-1501695139
  The data file's "Statistical" sheet has one row per state per legal time span.

Law types coded (1 if in effect, '.' = not applicable -> 0):
  any_nal              any naloxone access law
  pharm_any            pharmacist may dispense without a patient-specific prescription (any method)
  pharm_direct         ...via pharmacist prescriptive authority or direct legislative authorization
  pharm_standing       ...via standing order, protocol order, or naloxone collaborative practice agreement
  third_party          prescribing to third parties (family / friends of a person at risk)
  lay_immunity         civil or criminal immunity for lay administrators
  prescriber_immunity  civil or criminal immunity for prescribers
Adoption is treated as absorbing (first date a provision is in effect).

Outputs
  data/raw/pdaps/naloxone_laws.xlsx, data/raw/pdaps/naloxone_codebook.pdf
  data/clean/naloxone_law_adoption_dates.csv  one row per state: first effective date of each law type
  data/clean/naloxone_law_state_year.csv      state x year (1999-2024): share of year in effect, and
                                               a 0/1 indicator = in effect for at least half the year

Run from the project root:  python3 scripts/02_build_treatment.py
"""
import re, urllib.request
import numpy as np, pandas as pd

UA = {'User-Agent': 'Mozilla/5.0 (research script)'}
PAGE = 'https://pdaps.org/datasets/laws-regulating-administration-of-naloxone-1501695139'

def get(url):
    with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=180) as r:
        return r.read()

# ---- download: the dataset page embeds upload ids for the data file and codebook ------------
page = get(PAGE).decode('utf8', 'ignore')
def upload_id(key):
    m = re.search(r'"%s"\s*:\s*\{[^}]*?"\$id"\s*:\s*"([0-9a-f]{24})"' % key, page)
    return m.group(1) if m else None
data_id = upload_id('data_data') or '621e75309cd360097a8b4568'      # ids as of Dec 2026
code_id = upload_id('data_codebook') or '621e75239cd360087a8b4567'
open('data/raw/pdaps/naloxone_laws.xlsx', 'wb').write(get(f'https://monqcle.com/upload/{data_id}/download'))
open('data/raw/pdaps/naloxone_codebook.pdf', 'wb').write(get(f'https://monqcle.com/upload/{code_id}/download'))

# ---- code law types ------------------------------------------------------------------------
d = pd.read_excel('data/raw/pdaps/naloxone_laws.xlsx', 'Statistical')
d = d.rename(columns={'Jurisdictions': 'state', 'Effective Date': 'eff', 'Valid Through Date': 'thru'})
d['eff'] = pd.to_datetime(d.eff); d['thru'] = pd.to_datetime(d.thru)
num = d.drop(columns=['state', 'eff', 'thru']).replace('.', np.nan).apply(pd.to_numeric, errors='coerce')

laws = {
    'any_nal':        ['naaddressoaayn'],
    'pharm_any':      ['pharmacist-dispensing'],
    'pharm_direct':   ['pharmacist-dispensing-method_Pharmacist prescriptive authority',
                       'pharmacist-dispensing-method_Directly authorized by legislature'],
    'pharm_standing': ['pharmacist-dispensing-method_Standing order',
                       'pharmacist-dispensing-method_Protocol order',
                       'pharmacist-dispensing-method_Naloxone-specific collaborative practice agreement'],
    'third_party':    ['naloxone-thirdparty'],
    'lay_immunity':   ['naimmcrimprolpyn', 'naimmcivlialpyn'],
    'prescriber_immunity': ['nahealthcrimproyn', 'nahealthcivliayn'],
}
for k, cols in laws.items():
    d[k] = num[cols].max(axis=1).fillna(0).astype(int)

d = d.sort_values(['state', 'eff'])
rows, reversals = [], []
for st, g in d.groupby('state'):
    r = {'state': st}
    for k in laws:
        on = g[g[k] == 1]
        r[k + '_date'] = on.eff.min() if len(on) else pd.NaT
        if len(on) and ((g.eff > on.eff.min()) & (g[k] == 0)).any():
            reversals.append((st, k))            # provision later coded off; treated as absorbing
    rows.append(r)
t = pd.DataFrame(rows)
for k in laws:
    t[k + '_year'] = t[k + '_date'].dt.year.astype('Int64')
t.to_csv('data/clean/naloxone_law_adoption_dates.csv', index=False, date_format='%Y-%m-%d')

# ---- state x year panel ----------------------------------------------------------------------
P = []
for _, r in t.iterrows():
    for y in range(1999, 2025):
        row = {'state': r.state, 'year': y}
        s, e = pd.Timestamp(y, 1, 1), pd.Timestamp(y + 1, 1, 1)
        for k in laws:
            dt = r[k + '_date']
            frac = 0.0 if pd.isna(dt) else float(np.clip((e - max(dt, s)).days / (e - s).days, 0, 1))
            row[k + '_frac'] = round(frac, 3)
            row[k] = int(frac >= 0.5)
        P.append(row)
pd.DataFrame(P).to_csv('data/clean/naloxone_law_state_year.csv', index=False)

print('States:', t.state.nunique(), '| PDAPS coverage:', d.eff.min().date(), '-', d.thru.max().date())
print('Reversals (treated as absorbing):', reversals)
for k in laws:
    print(f'  {k:20s} adopted by 2022: {t[k + "_date"].notna().sum()}/51')
