"""PubChem occupancy ("dark-space") cross-reference.

Query PubChem (PUG-REST, exact InChIKey match) to determine whether a structure is indexed in the public
chemical literature. Honest semantics: a 404 means 'not indexed in PubChem as of the query date', NOT
'never synthesised'; a network/server error is reported as 'error', never as absent.

Network access is required for these functions; everything else in pherospace is offline.
"""
import time
import urllib.request
import urllib.error

_PUG = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/inchikey/{}/cids/TXT"


def pubchem_status(inchikey, retries=3, timeout=25):
    """Return ('present', cid) | ('absent', None) | ('error', None) for one InChIKey."""
    url = _PUG.format(inchikey)
    for attempt in range(retries):
        try:
            resp = urllib.request.urlopen(url, timeout=timeout)
            body = resp.read().decode().strip().splitlines()
            cid = body[0].strip() if body else ""
            if cid and cid != "0":
                return ("present", cid)
            return ("absent", None)
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return ("absent", None)
            time.sleep(1.0 + attempt)
        except Exception:
            time.sleep(1.0 + attempt)
    return ("error", None)


def darkspace(inchikeys, sleep=0.34, progress=None):
    """Cross-reference an iterable of InChIKeys against PubChem.

    Parameters
    ----------
    inchikeys : iterable of str
    sleep : float    delay between requests (default ~3/s, under PubChem's rate caps)
    progress : callable(done, total) or None

    Returns
    -------
    dict : inchikey -> {'status': 'present'|'absent'|'error', 'cid': str or None}
    """
    keys = list(inchikeys)
    out = {}
    for i, ik in enumerate(keys, 1):
        status, cid = pubchem_status(ik)
        out[ik] = {"status": status, "cid": cid}
        if progress is not None:
            progress(i, len(keys))
        if sleep:
            time.sleep(sleep)
    return out


def constitutionally_dark(results):
    """Given a darkspace() result dict, return the set of InChIKey skeletons (connectivity block) for which
    NO queried stereoisomer is present in PubChem -- the conservative, stereochemistry-robust dark set."""
    present_skel = {ik.split("-")[0] for ik, r in results.items() if r["status"] == "present"}
    dark_skel = {ik.split("-")[0] for ik, r in results.items() if r["status"] == "absent"}
    return dark_skel - present_skel
