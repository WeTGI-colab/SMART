# Traffic history

GitHub keeps clone and view statistics for 14 days. These files keep them for good.

`utils/collect_github_traffic.py` on the main branch takes a snapshot and merges it in, so the
record grows rather than rolling over. Daily rows are merged on the date, because a day is only
final once it has passed; the snapshot files append under the day they were taken.

Two things write here:

- `.github/workflows/traffic.yml`, daily at 03:17 UTC, which is what keeps this branch current.
- A launchd agent on a laptop, weekly, writing to `~/Library/Application Support/smart-traffic/
  metrics`. It came first and still runs. Both merge by date, so neither loses anything.

This branch holds nothing else. It was started from the laptop's history, which goes back to
19 September 2026 — before the Actions job existed, and further back than GitHub's own API can
reach.

| File | What it is |
|---|---|
| `traffic_clones.csv` | date, clones, uniques — one row per day |
| `traffic_views.csv` | date, views, uniques — one row per day |
| `referrers.csv` | where views came from, as a standing of the previous 14 days |
| `paths.csv` | which pages were viewed, same 14-day standing |
| `totals.csv` | counters that are cumulative rather than windowed: Docker Hub pulls, stars, forks, release-asset downloads |

A unique clone is counted per cloner per day, so the unique column does not add across days to a
number of people: someone who clones on Monday and again on Friday is two.
