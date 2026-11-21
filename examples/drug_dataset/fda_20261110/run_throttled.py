"""Run Get_CAS_from_compound_name.py without hitting PubChem's rate limit.

The original script sends requests as fast as it can. PubChem allows at most
5 requests per second, so after a few dozen names it answers
"429 Too Many Requests" and the script writes an "Error" row for that name.

This wrapper leaves the script itself unchanged. It only replaces
pubchempy.request with a version that waits 0.25 s between requests and
retries when PubChem is busy (429, 500, 502, 503, 504 or a network error), then
runs the script. Run it from this folder:

    python run_throttled.py
"""
import runpy
import time
import urllib.error

import pubchempy as pcp

_request = pcp.request
_last = [0.0]


def throttled_request(*args, **kwargs):
    for attempt in range(8):
        wait = 0.25 - (time.monotonic() - _last[0])
        if wait > 0:
            time.sleep(wait)
        _last[0] = time.monotonic()
        try:
            return _request(*args, **kwargs)
        except pcp.PubChemHTTPError as e:
            if e.code not in (429, 500, 502, 503, 504) or attempt == 7:
                raise
        except urllib.error.URLError:
            if attempt == 7:
                raise
        time.sleep(2 ** min(attempt, 5))


pcp.request = throttled_request
runpy.run_path("Get_CAS_from_compound_name.py", run_name="__main__")
