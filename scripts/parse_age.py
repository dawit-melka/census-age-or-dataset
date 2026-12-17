import re, numpy as np
def human_age_years(s):
    s = str(s)
    m = re.match(r"^(\d+)-year-old", s)
    if m: return float(m.group(1))
    m = re.match(r"^(\d+)-month-old", s)          # infant months
    if m: return float(m.group(1))/12
    m = re.search(r"(\w+) decade", s)               # e.g. 'sixth decade stage' -> midpoint
    dec = {"first":1,"second":2,"third":3,"fourth":4,"fifth":5,"sixth":6,"seventh":7,"eighth":8,"ninth":9,"tenth":10}
    if m and m.group(1) in dec: return dec[m.group(1)]*10 - 5.0
    m = re.match(r"^(\d+)-(\d+) year-old", s)
    if m: return (float(m.group(1))+float(m.group(2)))/2
    return np.nan
def mouse_age_months(s):
    s = str(s)
    m = re.match(r"^(\d+)-month-old", s)
    if m: return float(m.group(1))
    m = re.match(r"^(\d+)-week-old", s)
    if m: return float(m.group(1))*7/30.44
    m = re.match(r"^(\d+)-day-old", s) or re.match(r"^P(\d+)", s)
    if m: return float(m.group(1))/30.44
    return np.nan
