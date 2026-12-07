# RegNetLab small: a separate service for a shared host

`regnetlabsmall` is the studio with limits, for a host that serves many visitors from little hardware (for example chemgrid.org). It is the same code as the full edition; the environment variable `REGNETLAB_EDITION=small` switches the limits on (`src/grn_sim/edition.py`).

| | full edition | RegNetLab small |
|---|---|---|
| image | `grn-sim-phpiorn`, 2 GB | `regnetlabsmall`, 0.66 GB (no PyTorch, numba or test tools) |
| network size | 6 to 2,000 genes | **6 to 30 genes** |
| algorithms | 25 | the 25 that finish in seconds at 30 genes (all of them; slowest 1.8 s), by an explicit allow-list |
| real data sets | Norman, Replogle, OmniPath downloads | only the 9-gene *E. coli* SOS benchmark |
| single-cell screens, Virtual Cell tab, h5ad export | yes | no (HTTP 403; the two tabs are hidden) |
| process pools | up to 6 workers | 2 |
| resources | none set | **2 CPU cores, 2 GB memory, no swap** (Docker limits) |
| archive | 1 GB, 8 GB run store | empty at start, 0.3 GB run store |

Measured: the 25 algorithms take 0.2 to 1.8 s each at 30 genes under the limits, and memory stays near 170 MiB (`docs/results/regnetlab_small_timings.md`).

## Build and run

```bash
docker build -f Dockerfile.small -t regnetlabsmall:1.0.5 -t regnetlabsmall:latest .
docker compose -f docker-compose.small.yml up -d        # port 127.0.0.1:8090, volume regnetlabsmall-data
```

The compose file sets `cpus: 2`, `mem_limit: 2g`, `memswap_limit: 2g`, a read-only root file system (only `/app/data` and a 128 MB `/tmp` are writable), `no-new-privileges` and `pids_limit: 256`. The build runs a smoke test of the limits (`scripts/smoke_small.py`).
To move the image to another machine: `docker save regnetlabsmall:1.0.5 | gzip > regnetlabsmall-1.0.5.tar.gz`, then `docker load < regnetlabsmall-1.0.5.tar.gz` there.

## Put it behind the host's web server

The container listens on `127.0.0.1:8090` only. Give it its own host name (for example `regnetlab.chemgrid.org`) so that it is a service of its own; the studio expects to sit at the root of its host name, not under a sub-path. An nginx server block (the `Host` header must be passed on, the studio refuses cross-origin requests by comparing it with `Origin`):

```nginx
server {
    server_name regnetlab.chemgrid.org;
    listen 443 ssl;                       # certificate: certbot or the host's usual way
    client_max_body_size 1m;
    location / {
        proxy_pass http://127.0.0.1:8090;
        proxy_set_header Host $host;
        proxy_set_header X-Forwarded-For $remote_addr;
        proxy_read_timeout 180s;          # a run of 30 genes takes seconds; this is a safety margin
        limit_req zone=regnetlab burst=20 nodelay;   # define: limit_req_zone $binary_remote_addr zone=regnetlab:10m rate=5r/s;
    }
}
```

## Things to know before it faces the public

- **There is no login.** Anyone who can reach the host name can run simulations. The limits bound one run, not the number of visitors: use the rate limit above, and the CPU and memory limits keep a busy day from taking the host down.
- **All visitors share one state.** The studio keeps one current simulation in memory and one job queue; two visitors at the same time overwrite each other's current run (the engine answers 409 while a job runs). That is fine for a demonstration and for single users, not for a classroom of people working at the same moment; for that, run one container per group or use the full edition's archive.
- **The archive grows** in the volume (about 1 MB for every 10 to 20 runs of 30 genes; the run store is capped at 0.3 GB). Reset it with `docker compose -f docker-compose.small.yml down -v`.
- **Updates:** build a new image, `docker compose ... up -d`. The volume survives.
- The image is not hardened beyond the compose settings above and has not been reviewed for hostile use.

## Not done here

The service has not been installed on chemgrid.org (no access from this machine): the image, the compose file and the nginx block are ready, the host name, the certificate and the proxy are the host's.
