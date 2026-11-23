"""Every request must carry the per-session token (or the cookie it was exchanged for)."""
from fastapi.testclient import TestClient

from studio.server import COOKIE, create_app

TOKEN = "correct-horse-battery-staple"


def client():
    return TestClient(create_app(TOKEN), follow_redirects=False)


def test_no_token_is_refused():
    c = client()
    assert c.get("/").status_code == 403
    assert c.get("/api/session").status_code == 403


def test_wrong_token_is_refused():
    r = client().get("/?token=nope")
    assert r.status_code == 403
    assert COOKIE not in r.cookies


def test_right_token_sets_cookie_and_drops_token_from_the_url():
    c = client()
    r = c.get("/?token=" + TOKEN)
    assert r.status_code == 303
    assert r.headers["location"] == "/"              # the token is not kept in the address bar
    assert "token" not in r.headers["location"]
    assert "httponly" in r.headers["set-cookie"].lower()
    c.cookies.set(COOKIE, TOKEN)
    assert c.get("/").status_code == 200
    assert "cDNA Display NGS Studio" in c.get("/").text


def test_cookie_gives_access_to_the_api():
    c = client()
    c.cookies.set(COOKIE, TOKEN)
    j = c.get("/api/session").json()
    assert set(j) >= {"user", "node", "seconds_left", "warn"}


def test_wrong_cookie_is_refused():
    c = client()
    c.cookies.set(COOKIE, "stolen-or-guessed")
    assert c.get("/api/session").status_code == 403


def test_changes_need_the_page_header_as_well_as_the_cookie():
    c = client()
    c.cookies.set(COOKIE, TOKEN)
    assert c.post("/api/stop").status_code == 403                      # a cross-site form post has no header
    r = c.post("/api/stop", headers={"x-ngs-studio": "1"})
    assert r.status_code == 400                                        # allowed through; no job to stop in tests


def test_page_has_no_outside_links():
    c = client()
    c.cookies.set(COOKIE, TOKEN)
    html = c.get("/").text
    assert "http://" not in html and "https://" not in html            # no CDN, nothing leaves Quest
