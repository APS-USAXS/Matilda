"""matilda.tiled_client against recorded Tiled responses (no server needed)."""

import json
import os

import numpy as np
import pytest
import requests

from matilda import tiled_client as tc

FIXTURES = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                        "TestData", "tiled")
BASE = "http://tiled.test:8000"
CAT = "usaxs_MongoDB"


def fixture(name):
    with open(os.path.join(FIXTURES, name)) as fh:
        return json.load(fh)


class FakeResponse:
    def __init__(self, status=200, body=None, text=None):
        self.status_code = status
        self._body = body
        self.text = text if text is not None else json.dumps(body)

    def json(self):
        if self._body is None:
            raise ValueError("no JSON")
        return self._body


class FakeSession:
    """Records calls; answers from a list of queued responses or a handler."""

    def __init__(self, responses=None, handler=None):
        self.responses = list(responses or [])
        self.handler = handler
        self.calls = []

    def get(self, url, params=None, timeout=None):
        self.calls.append((url, params, timeout))
        if self.handler is not None:
            return self.handler(url, params)
        item = self.responses.pop(0)
        if isinstance(item, Exception):
            raise item
        return item


class FakeClock:
    def __init__(self):
        self.now = 100.0
        self.sleeps = []

    def clock(self):
        return self.now

    def sleep(self, dt):
        self.sleeps.append(dt)
        self.now += dt


def make_client(session, **kw):
    kw.setdefault("min_interval_s", 0.0)
    return tc.TiledClient(BASE, CAT, session=session, **kw)


# --- transport ----------------------------------------------------------------

def test_url_timeout_and_server_info():
    session = FakeSession([FakeResponse(body=fixture("server_info.json"))])
    client = make_client(session, timeout=7)
    info = client.server_info()
    assert info["library_version"]
    url, _, timeout = session.calls[0]
    assert url == f"{BASE}/api/v1/" and timeout == 7


def test_auth_required_false_on_beamline_server():
    client = make_client(FakeSession([FakeResponse(body=fixture("server_info.json"))]))
    assert client.auth_required() is False


def test_throttle_spaces_requests():
    clk = FakeClock()
    session = FakeSession(handler=lambda url, params: FakeResponse(body={}))
    client = tc.TiledClient(BASE, CAT, session=session, min_interval_s=0.5,
                            clock=clk.clock, sleep=clk.sleep)
    client.server_info()
    assert clk.sleeps == []                 # first request is never delayed
    clk.now += 0.2
    client.server_info()
    assert clk.sleeps == [pytest.approx(0.3)]
    clk.now += 1.0
    client.server_info()
    assert len(clk.sleeps) == 1             # enough time passed, no wait


@pytest.mark.parametrize("exc", [requests.ConnectionError("refused"),
                                 requests.Timeout("slow")])
def test_network_failures_become_unavailable(exc):
    client = make_client(FakeSession([exc]))
    with pytest.raises(tc.TiledUnavailable):
        client.server_info()


def test_no_such_field_is_typed():
    err = fixture("error_no_such_field.json")
    client = make_client(FakeSession([FakeResponse(err["status"], err["body"])]))
    with pytest.raises(tc.TiledNoSuchField) as info:
        client.stream_columns("uid", "primary", err["request_fields"])
    assert info.value.field == "no_such_field"
    assert info.value.status == 400


def test_other_http_errors_are_bad_response():
    client = make_client(FakeSession([FakeResponse(500, text="Internal Server Error")]))
    with pytest.raises(tc.TiledBadResponse) as info:
        client.server_info()
    assert info.value.status == 500
    assert not isinstance(info.value, tc.TiledNoSuchField)


def test_non_json_body_is_bad_response():
    client = make_client(FakeSession([FakeResponse(200, None, text="<html>")]))
    with pytest.raises(tc.TiledBadResponse):
        client.server_info()


class CountingAuth:
    def __init__(self, refresh_ok):
        self.refresh_ok = refresh_ok
        self.applied = 0
        self.refreshed = 0

    def apply(self, session):
        self.applied += 1

    def refresh(self):
        self.refreshed += 1
        return self.refresh_ok

    def describe(self):
        return "test"


def test_401_refreshes_once_then_succeeds():
    auth = CountingAuth(refresh_ok=True)
    session = FakeSession([FakeResponse(401, {"detail": "expired"}), FakeResponse(body={})])
    assert make_client(session, auth=auth).server_info() == {}
    assert (auth.applied, auth.refreshed, len(session.calls)) == (2, 1, 2)


def test_401_without_refresh_raises_auth_error():
    auth = CountingAuth(refresh_ok=False)
    session = FakeSession([FakeResponse(401, {"detail": "login required"})])
    with pytest.raises(tc.TiledAuthError, match="login required"):
        make_client(session, auth=auth).server_info()
    assert len(session.calls) == 1


def test_403_after_refresh_raises_auth_error():
    auth = CountingAuth(refresh_ok=True)
    session = FakeSession([FakeResponse(403, {"detail": "no"}), FakeResponse(403, {"detail": "no"})])
    with pytest.raises(tc.TiledAuthError):
        make_client(session, auth=auth).server_info()
    assert auth.refreshed == 1


def test_auth_from_config():
    assert isinstance(tc.auth_from_config({"tiled_auth": "none"}), tc.NoAuth)
    with pytest.raises(NotImplementedError, match="api_key"):
        tc.auth_from_config({"tiled_auth": "api_key"})


def test_from_config_uses_site_settings():
    from matilda import config
    cfg = config.load_config()
    cfg.update(tiled_url="https://t.example", tiled_catalog="cat", tiled_timeout_s=3,
               tiled_min_interval_s=0.2)
    client = tc.TiledClient.from_config(cfg, session=FakeSession())
    assert (client.base_url, client.catalog, client.timeout, client.min_interval_s) == \
        ("https://t.example", "cat", 3, 0.2)


# --- search -------------------------------------------------------------------

def test_search_params():
    client = make_client(FakeSession())
    p = client.search_params(["tune_ar", "find_ar"], since=10.0, until=20.0, limit=999,
                             offset=5)
    assert p["page[limit]"] == tc.MAX_PAGE
    assert p["page[offset]"] == 5
    assert p["sort"] == "-time"
    assert p["filter[in][condition][key]"] == "plan_name"
    assert json.loads(p["filter[in][condition][value]"]) == ["tune_ar", "find_ar"]
    assert p["filter[time_range][condition][since]"] == 10.0
    assert p["filter[time_range][condition][until]"] == 20.0
    assert p["select_metadata"] == tc.SELECT_METADATA
    open_ended = client.search_params()
    assert not any(k.startswith("filter[") for k in open_ended)


def test_search_parses_recorded_page():
    body = fixture("search_tunes.json")
    session = FakeSession([FakeResponse(body=body)])
    page = make_client(session).search(["tune_ar"], limit=20)
    assert page.total == body["meta"]["count"]
    assert len(page.runs) == len(body["data"])
    run = page.runs[0]
    assert run.uid == body["data"][0]["id"]
    assert run.plan_name.startswith(("tune_", "find_"))
    assert run.motors and run.detectors
    assert isinstance(run.time, float)
    assert run.finished
    assert session.calls[0][0] == f"{BASE}/api/v1/search/{CAT}"


def test_run_summary_accepts_plain_and_selected_metadata():
    md = {"plan_name": "tune_mr", "scan_id": 7, "time": 1.5, "motors": ["m_stage_r"],
          "detectors": ["I0", "fx4"], "exit_status": None}
    plain = tc.RunSummary.from_search_entry({"id": "u1", "attributes": {"metadata": md}})
    wrapped = tc.RunSummary.from_search_entry(
        {"id": "u1", "attributes": {"metadata": {"selected": md}}})
    assert plain == wrapped
    assert plain.motors == ("m_stage_r",) and not plain.finished and not plain.succeeded


def test_iter_search_pages_and_stops():
    def entry(i):
        return {"id": f"u{i}", "attributes": {"metadata": {"selected": {"plan_name": "tune_ar",
                                                                      "time": float(i)}}}}

    total = 7

    def handler(url, params):
        off, lim = params["page[offset]"], params["page[limit]"]
        data = [entry(i) for i in range(off, min(off + lim, total))]
        return FakeResponse(body={"data": data, "meta": {"count": total}})

    session = FakeSession(handler=handler)
    runs = list(make_client(session).iter_search(["tune_ar"], max_runs=100, page_size=3))
    assert [r.uid for r in runs] == [f"u{i}" for i in range(7)]
    assert len(session.calls) == 3
    session.calls.clear()
    runs = list(make_client(session).iter_search(["tune_ar"], max_runs=4, page_size=3))
    assert len(runs) == 4
    assert [c[1]["page[limit]"] for c in session.calls] == [3, 1]


def test_iter_search_drops_run_repeated_after_a_new_run_starts():
    """S6: a run starting between two page requests shifts the listing by one."""
    def entry(name):
        return {"id": name, "attributes": {"metadata": {"selected": {"plan_name": "tune_ar"}}}}

    listing = ["u3", "u2", "u1", "u0"]                     # newest first

    def handler(url, params):
        off, lim = params["page[offset]"], params["page[limit]"]
        if off > 0 and "new" not in listing:
            listing.insert(0, "new")                      # starts after the first page
        data = [entry(u) for u in listing[off:off + lim]]
        return FakeResponse(body={"data": data, "meta": {"count": len(listing)}})

    runs = list(make_client(FakeSession(handler=handler)).iter_search(
        ["tune_ar"], max_runs=100, page_size=2))
    uids = [r.uid for r in runs]
    assert len(uids) == len(set(uids))
    assert set(uids) >= {"u3", "u2", "u1", "u0"}


# --- stream data ----------------------------------------------------------------

def test_stream_columns_from_fixture():
    body = fixture("primary_tune_ar_4330.json")
    session = FakeSession([FakeResponse(body=body)])
    cols = make_client(session).stream_columns("uid1", "primary", ["a_stage_r", "UPD"])
    assert set(cols) == {"a_stage_r", "UPD"}
    assert cols["UPD"].dtype == np.float64 and cols["UPD"].shape == cols["a_stage_r"].shape
    url, params, _ = session.calls[0]
    assert url == f"{BASE}/api/v1/node/full/{CAT}/uid1/primary/data"
    assert ("field", "a_stage_r") in params and ("field", "UPD") in params
    assert ("format", "json") in params


def test_stream_columns_rejects_missing_or_non_numeric():
    client = make_client(FakeSession([FakeResponse(body={"a": [1, 2]})]))
    with pytest.raises(tc.TiledBadResponse, match="lacks"):
        client.stream_columns("u", "primary", ["a", "b"])
    client = make_client(FakeSession([FakeResponse(body={"a": ["x", "y"]})]))
    with pytest.raises(tc.TiledBadResponse, match="not numeric"):
        client.stream_columns("u", "primary", ["a"])
    with pytest.raises(ValueError):
        client.stream_columns("u", "primary", [])


def test_list_columns_from_fixture():
    session = FakeSession([FakeResponse(body=fixture("primary_keys_tune_ar_4330.json"))])
    cols = make_client(session).list_columns("uid1", "primary")
    assert {"UPD", "a_stage_r", "I0"} <= set(cols)
    assert len(cols) > 50
    assert session.calls[0][0] == f"{BASE}/api/v1/search/{CAT}/uid1/primary/data"


def test_list_columns_page_limit_within_max_page():
    """S5: the listing never asks for more than MAX_PAGE (the server answered 300)."""
    session = FakeSession([FakeResponse(body=fixture("primary_keys_tune_ar_4330.json"))])
    make_client(session).list_columns("uid1", "primary")
    assert len(session.calls) == 1
    params = session.calls[0][1]
    assert params["page[limit]"] <= tc.MAX_PAGE <= 300
    assert params["page[offset]"] == 0


def test_list_columns_pages_through_wide_streams():
    names = [f"c{i}" for i in range(tc.MAX_PAGE + 7)]

    def handler(url, params):
        off, lim = params["page[offset]"], params["page[limit]"]
        assert lim <= tc.MAX_PAGE
        return FakeResponse(body={"data": [{"id": n} for n in names[off:off + lim]],
                                  "meta": {"count": len(names)}})

    session = FakeSession(handler=handler)
    assert make_client(session).list_columns("uid1", "primary") == names
    assert len(session.calls) == 2

    def no_meta(url, params):                              # exactly one full page, no count
        off, lim = params["page[offset]"], params["page[limit]"]
        return FakeResponse(body={"data": [{"id": n} for n in names[:tc.MAX_PAGE][off:off + lim]]})

    session = FakeSession(handler=no_meta)
    assert make_client(session).list_columns("uid1", "primary") == names[:tc.MAX_PAGE]
    assert len(session.calls) == 2                         # the second, empty page ends it
