"""
Measured Kovats retention indices (KI) for monounsaturated C12/C14/C16 alcohols, aldehydes, acetates on
DB-5 (nonpolar) and DB-WAX (polar), transcribed VERBATIM from:
  Marques FA, McElfresh JS, Millar JG (2000) "Kovats Retention Indexes of Monounsaturated C12, C14 and C16
  Alcohols, Acetates and Aldehydes Commonly Found in Lepidopteran Pheromone Blends", J. Braz. Chem. Soc.
  11(6):592-599. Tables 2-7. Open access (SciELO).

Accuracy floor (paper, p.594): carefully reproduced interlaboratory variation is 2-5 KI units. We carry +/-5 KI
as the declared measurement floor.

Row layout per (column, chain length): position -> [Ald_E, Ald_Z, OH_E, OH_Z, OAc_E, OAc_Z]; None = not measured
(e.g. position-2 alcohols/acetates, alpha,beta-unsaturated). 'sat' -> [Ald, OH, OAc] (saturated reference).
Terminal-position (n-1) vinyl rows from the paper are OMITTED: our candidate space is positions 2..n-2 only.
Notes from the paper preserved: position-2 aldehydes have uncertain Z/E (**); C16 DB-WAX Delta3 aldehyde KI 2158
flagged unreliable (***) but transcribed as published.

TERM index: 0=aldehyde, 1=alcohol, 2=acetate. GEOM index within a terminal: 0=E, 1=Z.
"""

# column -> nC -> position -> [AldE, AldZ, OHE, OHZ, OAcE, OAcZ]
DB5 = {
    12: {
        "sat": [1407, 1473, 1609],
        2:  [1466, 1467, None, None, None, None],
        3:  [1399, 1399, 1451, 1457, 1593, 1591],
        4:  [1396, 1393, 1460, 1457, 1596, 1589],
        5:  [1394, 1389, 1464, 1461, 1597, 1592],
        6:  [1396, 1394, 1462, 1461, 1598, 1593],
        7:  [1397, 1396, 1465, 1463, 1600, 1598],
        8:  [1399, 1401, 1466, 1468, 1602, 1605],
        9:  [1403, 1407, 1470, 1473, 1607, 1611],
        10: [1412, 1424, 1478, 1490, 1615, 1630],
    },
    14: {
        "sat": [1615, 1677, 1811],
        2:  [1674, 1674, None, None, None, None],
        3:  [1601, 1599, 1663, 1662, 1796, 1791],
        4:  [1602, 1599, 1664, 1660, 1796, 1787],
        5:  [1599, 1594, 1665, 1662, 1795, 1790],
        6:  [1599, 1597, 1662, 1660, 1796, 1789],
        7:  [1600, 1597, 1663, 1660, 1797, 1792],
        8:  [1601, 1599, 1665, 1663, 1798, 1796],
        9:  [1604, 1603, 1668, 1667, 1801, 1801],
        10: [1606, 1609, 1669, 1673, 1803, 1807],
        11: [1610, 1615, 1673, 1678, 1810, 1812],
        12: [1619, 1632, 1682, 1695, 1817, 1831],
    },
    16: {
        "sat": [1819, 1882, 2013],
        2:  [1880, 1879, None, None, None, None],
        3:  [1808, 1807, 1865, 1868, 1994, 1994],
        4:  [1806, 1804, 1868, 1865, 2000, 1987],
        5:  [1803, 1799, 1869, 1867, 1995, 1989],
        6:  [1803, 1799, 1866, 1863, 1997, 1987],
        7:  [1804, 1798, 1871, 1862, 1995, 1988],
        8:  [1803, 1798, 1866, 1862, 1995, 1990],
        9:  [1804, 1800, 1868, 1863, 1998, 1993],
        10: [1806, 1804, 1869, 1867, 2000, 1998],
        11: [1810, 1809, 1877, 1874, 2004, 2004],
        12: [1813, 1816, 1877, 1879, 2008, 2011],
        13: [1815, 1820, 1878, 1884, 2010, 2016],
        14: [1824, 1838, 1887, 1902, 2018, 2033],
    },
}

DBWAX = {
    12: {
        "sat": [1700, 1970, 1880],
        2:  [1844, 1846, None, None, None, None],
        3:  [1736, 1736, 1965, 1989, 1894, 1896],
        4:  [1732, 1733, 1995, 1996, 1899, 1891],
        5:  [1725, 1724, 2003, 2007, 1904, 1901],
        6:  [1731, 1734, 2001, 2007, 1905, 1905],
        7:  [1732, 1737, 2004, 2009, 1908, 1911],
        8:  [1733, 1743, 2005, 2016, 1910, 1920],
        9:  [1742, 1752, 2013, 2024, 1920, 1929],
        10: [1763, 1781, 2035, 2054, 1942, 1961],
    },
    14: {
        "sat": [1910, 2177, 2087],
        2:  [2059, 2060, None, None, None, None],
        3:  [1940, 1945, 2201, 2196, 2104, 2101],
        4:  [1940, 1940, 2201, 2201, 2104, 2093],
        5:  [1932, 1930, 2207, 2209, 2108, 2103],
        6:  [1936, 1937, 2203, 2207, 2107, 2103],
        7:  [1935, 1937, 2204, 2206, 2108, 2108],
        8:  [1938, 1940, 2207, 2210, 2111, 2113],
        9:  [1942, 1946, 2211, 2215, 2116, 2120],
        10: [1943, 1954, 2212, 2223, 2118, 2128],
        11: [1953, 1963, 2221, 2232, 2129, 2137],
        12: [1976, 1994, 2243, 2263, 2150, 2169],
    },
    16: {
        "sat": [2120, 2385, 2294],
        2:  [2279, 2278, None, None, None, None],
        3:  [2158, 2158, 2384, 2407, 2307, 2310],
        4:  [2151, 2151, 2409, 2410, 2314, 2300],
        5:  [2143, 2140, 2415, 2417, 2314, 2308],
        6:  [2146, 2145, 2410, 2412, 2313, 2306],
        7:  [2144, 2144, 2413, 2410, 2312, 2308],
        8:  [2144, 2144, 2411, 2411, 2314, 2312],
        9:  [2146, 2147, 2413, 2413, 2317, 2315],
        10: [2150, 2152, 2416, 2419, 2321, 2322],
        11: [2156, 2159, 2423, 2427, 2325, 2330],
        12: [2157, 2168, 2422, 2433, 2328, 2339],
        13: [2166, 2177, 2430, 2441, 2337, 2347],
        14: [2189, 2210, 2451, 2472, 2359, 2379],
    },
}

COLS = {"db5": DB5, "dbwax": DBWAX}
_TERM_IDX = {"aldehyde": 0, "alcohol": 1, "acetate": 2}
KI_FLOOR = 5   # declared measurement accuracy floor (KI units), Marques 2000 p.594

def measured_ki(col, nC, position, geom, terminal):
    """Return measured KI or None. geom in {'E','Z'}; terminal in {aldehyde,alcohol,acetate}."""
    tbl = COLS[col].get(nC)
    if tbl is None or position not in tbl:
        return None
    row = tbl[position]
    ti = _TERM_IDX[terminal]
    gi = 0 if geom == "E" else 1
    return row[ti * 2 + gi]

def saturated_ki(col, nC, terminal):
    tbl = COLS[col].get(nC)
    if tbl is None or "sat" not in tbl:
        return None
    return tbl["sat"][_TERM_IDX[terminal]]

# per-(terminal,column) saturated KI increment per 2-carbon step (mean of C14-C12 and C16-C14), for C10/C18 extrap
def chain_increment(col, terminal):
    s12 = saturated_ki(col, 12, terminal); s14 = saturated_ki(col, 14, terminal); s16 = saturated_ki(col, 16, terminal)
    return ((s14 - s12) + (s16 - s14)) / 2.0

_NEAREST = {10: 12, 18: 16}   # chain-extrapolation anchors for C10 / C18

def predict_ri(column, n_carbons, double_bonds, terminal):
    """Predict a Kovats retention index with an honest provenance flag.

    Parameters
    ----------
    column : {'db5', 'dbwax'}
    n_carbons : int          chain length (10, 12, 14, 16, 18)
    double_bonds : list of (position, geom)   geom in {'E', 'Z'}; [] for saturated
    terminal : {'aldehyde', 'alcohol', 'acetate'}

    Returns
    -------
    (ri, domain) : (int or None, str)
        domain is one of 'measured' (C12/14/16 monoene, the gold value),
        'measured_sat', 'extrap_chain' (C10/C18 monoene), 'extrap_sat', or
        'out_of_domain' (dienes, Delta2 non-aldehydes, no measured analog -> ri=None).
        No retention index is ever fabricated; out-of-domain returns None.
    """
    dbs = sorted(tuple(x) for x in double_bonds)
    if len(dbs) == 0:
        if n_carbons in (12, 14, 16):
            return saturated_ki(column, n_carbons, terminal), "measured_sat"
        if n_carbons in _NEAREST:
            base = saturated_ki(column, _NEAREST[n_carbons], terminal)
            if base is None:
                return None, "out_of_domain"
            step = chain_increment(column, terminal) * (n_carbons - _NEAREST[n_carbons]) / 2.0
            return round(base + step), "extrap_sat"
        return None, "out_of_domain"
    if len(dbs) >= 2:
        return None, "out_of_domain"          # dienes: not assumed additive in this version
    pos, geom = dbs[0]
    if n_carbons in (12, 14, 16):
        ki = measured_ki(column, n_carbons, pos, geom, terminal)
        return (ki, "measured") if ki is not None else (None, "out_of_domain")
    if n_carbons in _NEAREST:
        base = measured_ki(column, _NEAREST[n_carbons], pos, geom, terminal)
        if base is None:
            return None, "out_of_domain"
        step = chain_increment(column, terminal) * (n_carbons - _NEAREST[n_carbons]) / 2.0
        return round(base + step), "extrap_chain"
    return None, "out_of_domain"


if __name__ == "__main__":
    # transcription self-checks (hand-verified against the PDF)
    assert measured_ki("db5", 16, 11, "Z", "acetate") == 2004    # Z11-16:OAc DB-5
    assert measured_ki("db5", 14, 9, "Z", "acetate") == 1801     # Z9-14:OAc DB-5
    assert measured_ki("dbwax", 14, 9, "Z", "acetate") == 2120   # Z9-14:OAc DB-WAX
    assert saturated_ki("db5", 16, "acetate") == 2013            # hexadecyl acetate ~ NIST 2010
    assert measured_ki("db5", 12, 7, "E", "alcohol") == 1465
    print("transcription self-checks PASS")
    for col in ("db5", "dbwax"):
        for t in ("aldehyde", "alcohol", "acetate"):
            print(f"  {col} {t:9s} sat C12/14/16 = "
                  f"{saturated_ki(col,12,t)}/{saturated_ki(col,14,t)}/{saturated_ki(col,16,t)}  "
                  f"incr/2C = {chain_increment(col,t):+.1f}")
