## Where to view — the URL list

With the server running from `~/eclipse/docs`, every page is at:

**`http://localhost:8000/<filename>`**

| Page | URL |
|---|---|
| **Home / landing** | `http://localhost:8000/index.html` |
| **MLST** | `http://localhost:8000/pages/mlst.html` |
| **Serotypes** | `http://localhost:8000/pages/serotypes.html` |
| **CHTyper** | `http://localhost:8000/pages/chtyper.html` |
| **Phylogroups** | `http://localhost:8000/pages/phylogroups.html` |
| **Master table** | `http://localhost:8000/master.html` |
| **Statistics** | `http://localhost:8000/statistics.html` |

Data files (not browsable in HTML but visible):
- `http://localhost:8000/data/mlst.json`
- `http://localhost:8000/data/master.json`
- `http://localhost:8000/data/statistics.json`
- …etc.

---

## The three-step launch

### Step 1 — Start the server

```bash
cd ~/eclipse/docs
python3 -m http.server 8000 --bind 127.0.0.1
```

You should see:

```
Serving HTTP on 127.0.0.1 port 8000 (http://127.0.0.1:8000/) ...
```

**Leave this terminal running.** Every request logs here — that's how you'll see if `fetch()` works.

### Step 2 — Open the browser

In a **new tab**, go to:

```
http://localhost:8000/statistics.html
```

(or whichever page you want to test)

### Step 3 — Hard-reload to bypass the old October cache

On the page you just opened:

- **Linux/Windows:** `Ctrl + Shift + R`
- **Mac:** `Cmd + Shift + R`

Or: open DevTools (`F12`) → Network tab → check **"Disable cache"** → reload normally.

**Without this, your browser will serve the old 579 KB October file and you'll see 1,816 rows again.**

---

## How to know it worked

### In the terminal (server log)

When you load `statistics.html`, you should see all three lines:

```
"GET /statistics.html HTTP/1.1" 200 -
"GET /assets/chart.min.js HTTP/1.1" 200 -
"GET /data/statistics.json HTTP/1.1" 200 -
```

If you see the first two but not the third → the shell isn't calling `fetch()`. That means the file is still the old one — verify with `ls -lh statistics.html` (should be ~56 KB, dated today).

### In the browser (page itself)

Header stat cards should read:

```
37,054          ~31,331        84.6%          2,704
Accessions      Fully typed    Full coverage  Unique STs
```

**If they say 1,816 / 1,646 / 309** → still the old file. Repeat Step 3 (hard-reload). If still old after hard-reload, run `ls -lh ~/eclipse/docs/statistics.html` and check the date/size.

### In the browser console (F12 → Console)

You should see:

```
ECLIPSE statistics: 37,054 rows loaded
```

**If you see nothing** → the fetch never fired.
**If you see `Failed to fetch`** → server isn't running, or wasn't running at the moment the fetch fired.
**If you see `Failed to load data: HTTP 404`** → `data/statistics.json` missing.

---

## If you want to test all pages quickly

After the server is up, open these in order and confirm each loads:

1. `http://localhost:8000/` — landing page
2. `http://localhost:8000/pages/mlst.html` — purple theme, 37,054 rows
3. `http://localhost:8000/pages/serotypes.html` — cyan theme
4. `http://localhost:8000/pages/chtyper.html` — violet theme
5. `http://localhost:8000/pages/phylogroups.html` — green theme
6. `http://localhost:8000/master.html` — amber theme, all columns combined
7. `http://localhost:8000/statistics.html` — green dashboard with charts

**Each one after the first should load fast** because the browser caches `chart.min.js` and per-page data files after the first hit.

---

## To stop the server

In the terminal running it:

```
Ctrl + C
```

That's the `Keyboard interrupt received, exiting.` you saw before. Normal.

---

## TL;DR

1. `cd ~/eclipse/docs && python3 -m http.server 8000 --bind 127.0.0.1`
2. Open `http://localhost:8000/statistics.html` in a **new tab**
3. **`Ctrl+Shift+R`** — hard-reload, mandatory to bypass the October cache
4. Watch the terminal log for `GET /data/statistics.json 200`
5. Stat cards should read **37,054**, not 1,816

Go. 🦖
