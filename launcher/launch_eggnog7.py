#!/usr/bin/env python3
"""Run eggNOG 7 on CLOWM for a list of SPIRE samples, reading from and writing to Aruna.

plan    size the samples on Aruna, batch them and write a run directory (read-only)
submit  upload samplesheets and submit the runs; resumable
status  refresh and show the runs
check   list samples whose outputs are missing on Aruna (read-only)

Environment: CLOWM_API_TOKEN, AWS_ACCESS_KEY_ID, AWS_SECRET_ACCESS_KEY
"""
import argparse
import csv
import io
import json
import os
import sys
import time
from concurrent.futures import ThreadPoolExecutor

import boto3
import requests
from botocore.client import Config
from botocore.exceptions import ClientError

CLOWM = {
    "staging": "https://clowm-staging.bi.denbi.de/api/v1",
    "live": "https://clowm.bi.denbi.de/api/v1",
}
ARUNA_ENDPOINT = "https://s3.node-1.v3.aruna-engine.org"
INPUT_BUCKET = "genes"
OUTPUT_BUCKET = "eggnog7"
PROTEINS_SUFFIX = ".psa_megahit.prodigal.faa.gz"
EMPTY_GZIP_BYTES = 100
MAX_SAMPLES_PER_BATCH = 500
ACTIVE = {"SUBMITTING", "PENDING", "SCHEDULED", "RUNNING"}


def env(name):
    value = os.environ.get(name)
    if not value:
        raise SystemExit(f"[ERROR] {name} is not set")
    return value


def s3_client():
    return boto3.client(
        "s3",
        endpoint_url=ARUNA_ENDPOINT,
        region_name="us-east-1",
        aws_access_key_id=env("AWS_ACCESS_KEY_ID"),
        aws_secret_access_key=env("AWS_SECRET_ACCESS_KEY"),
        config=Config(signature_version="s3v4", s3={"addressing_style": "path"},
                      max_pool_connections=8, retries={"max_attempts": 8, "mode": "standard"}),
    )


def object_size(s3, bucket, key):
    for attempt in range(4):
        try:
            return s3.head_object(Bucket=bucket, Key=key)["ContentLength"]
        except ClientError as e:
            status = e.response["ResponseMetadata"]["HTTPStatusCode"]
            if status == 404:
                return None
            if status != 403 or attempt == 3:
                raise
            time.sleep(2 ** attempt)


def object_sizes(s3, bucket, keys):
    with ThreadPoolExecutor(8) as pool:
        return dict(zip(keys, pool.map(lambda k: object_size(s3, bucket, k), keys)))


class Clowm:
    def __init__(self, instance):
        self.base = CLOWM[instance]
        self.session = requests.Session()
        self.session.headers["X-CLOWM-TOKEN"] = env("CLOWM_API_TOKEN")

    def get(self, path, **params):
        for attempt in range(5):
            try:
                resp = self.session.get(self.base + path, params=params, timeout=60)
                if resp.status_code < 500:
                    break
            except requests.exceptions.RequestException:
                if attempt == 4:
                    raise
            time.sleep(5 * 2 ** attempt)
        self.raise_for(resp)
        return resp.json()

    def post(self, path, body):
        resp = self.session.post(self.base + path, json=body, timeout=120)
        self.raise_for(resp)
        return resp.json()

    @staticmethod
    def raise_for(resp):
        if not resp.ok:
            raise SystemExit(f"[ERROR] {resp.request.method} {resp.request.url}: "
                             f"{resp.status_code} {resp.text[:500]}")

    def s3_endpoint_id(self):
        uid = self.get("/users/me")["uid"]
        found = [e for e in self.get("/s3_endpoints", uid=uid)
                 if e["endpoint"].rstrip("/") == ARUNA_ENDPOINT]
        if len(found) != 1:
            raise SystemExit(f"[ERROR] {len(found)} S3 providers registered on CLOWM for "
                             f"{ARUNA_ENDPOINT}, expected 1")
        return found[0]["endpoint_id"]

    def find_execution(self, name):
        uid = self.get("/users/me")["uid"]
        for execution in self.get("/workflow_executions", executor_id=uid, per_page=100):
            if execution["execution_name"] == name:
                return execution["execution_id"]
        return None


def load(run_dir):
    with open(os.path.join(run_dir, "state.json")) as f:
        return json.load(f)


def save(run_dir, state):
    path = os.path.join(run_dir, "state.json")
    with open(path + ".tmp", "w") as f:
        json.dump(state, f, indent=1)
    os.replace(path + ".tmp", path)


def make_batches(sizes, limit):
    batches = []
    for sample, size in sorted(sizes.items(), key=lambda x: (-x[1], x[0])):
        for batch in batches:
            if batch["size"] + size <= limit and len(batch["samples"]) < MAX_SAMPLES_PER_BATCH:
                break
        else:
            batch = {"size": 0, "samples": []}
            batches.append(batch)
        batch["samples"].append(sample)
        batch["size"] += size
    return batches


def output_key(state, sample):
    suffix = "annotations" if state["annotate"] else "seed_orthologs"
    return f"{state['prefix']}/{sample}/eggnog_mapper/{sample}.emapper.{suffix}.gz"


def missing_samples(s3, state, samples):
    keys = {output_key(state, s): s for s in samples}
    return [keys[k] for k, size in object_sizes(s3, OUTPUT_BUCKET, list(keys)).items() if not size]


def add_runs(state, sizes):
    batches = make_batches(sizes, state["batch_gb"] * 1e9)
    for i in range(0, len(batches), state["batches_per_run"]):
        number = len(state["runs"]) + 1
        state["runs"].append({
            "name": f"eggnog7-{state['name']}-{number:03d}",
            "batches": batches[i:i + state["batches_per_run"]],
            "status": "PLANNED",
            "execution_id": None,
        })


def samplesheet(run):
    out = io.StringIO()
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(["sample", "proteins", "batch"])
    for n, batch in enumerate(run["batches"], 1):
        for sample in batch["samples"]:
            writer.writerow([sample, f"s3://{INPUT_BUCKET}/{sample}{PROTEINS_SUFFIX}",
                             f"{run['name']}-b{n:03d}"])
    return out.getvalue()


def show(state):
    for run in state["runs"]:
        n = sum(len(b["samples"]) for b in run["batches"])
        gb = sum(b["size"] for b in run["batches"]) / 1e9
        print(f"{run['name']}  {run['status']:<10}  {len(run['batches'])} batches  "
              f"{n} samples  {gb:.2f} GB  {run['execution_id'] or ''}")


def cmd_plan(args):
    if os.path.exists(os.path.join(args.run_dir, "state.json")):
        raise SystemExit(f"[ERROR] {args.run_dir} already holds a plan")
    with open(args.samples) as f:
        samples = list(dict.fromkeys(line.split()[0] for line in f if line.strip()))
    state = {
        "name": os.path.basename(os.path.normpath(args.run_dir)),
        "prefix": args.prefix.strip("/"),
        "batch_gb": args.batch_gb,
        "batches_per_run": args.batches_per_run,
        "annotate": not args.no_annotate,
        "runs": [],
    }
    s3 = s3_client()
    if not args.redo:
        todo = missing_samples(s3, state, samples)
        print(f"{len(samples) - len(todo)} of {len(samples)} samples already have outputs")
        samples = todo
    keys = {s: f"{s}{PROTEINS_SUFFIX}" for s in samples}
    found = object_sizes(s3, INPUT_BUCKET, list(keys.values()))
    sizes = {s: found[k] for s, k in keys.items()}
    absent = [s for s, size in sizes.items() if size is None]
    empty = [s for s, size in sizes.items() if size is not None and size < EMPTY_GZIP_BYTES]
    for s in absent + empty:
        del sizes[s]
    os.makedirs(args.run_dir, exist_ok=True)
    for name, skipped in (("no_proteins_on_aruna", absent), ("empty_proteins", empty)):
        if skipped:
            with open(os.path.join(args.run_dir, f"{name}.txt"), "w") as f:
                f.writelines(s + "\n" for s in skipped)
            print(f"skipped {len(skipped)} samples, see {name}.txt")
    add_runs(state, sizes)
    save(args.run_dir, state)
    show(state)


def refresh(clowm, run_dir, state):
    for run in state["runs"]:
        if run["status"] not in ACTIVE:
            continue
        if not run["execution_id"]:
            run["execution_id"] = clowm.find_execution(run["name"])
            if not run["execution_id"]:
                run["status"] = "PLANNED"
                continue
        status = clowm.get(f"/workflow_executions/{run['execution_id']}")["status"]
        if status != run["status"]:
            print(f"{time.strftime('%F %T')} {run['name']} {run['status']} -> {status}", flush=True)
            run["status"] = status
    save(run_dir, state)


def submit_run(clowm, s3, endpoint_id, run_dir, state, run, config, logs):
    key = f"samplesheets/{run['name']}.csv"
    s3.put_object(Bucket=OUTPUT_BUCKET, Key=key, Body=samplesheet(run).encode(),
                  ContentType="text/csv")
    parameters = {
        **config["parameters"],
        "input": f"s3://{OUTPUT_BUCKET}/{key}",
        "outdir": f"s3://{OUTPUT_BUCKET}/{state['prefix']}",
        "annotate": state["annotate"],
    }
    body = {
        "parameters": parameters,
        "execution_name": run["name"],
        "s3_endpoint_id": endpoint_id,
    }
    if logs:
        body["logs_s3_path"] = f"s3://{OUTPUT_BUCKET}/logs/{run['name']}"
    path = "/workflow_executions"
    if "repository_url" in config:
        path += "/arbitrary"
        body.update({k: config[k] for k in
                     ("repository_url", "git_commit_hash", "nextflow_version")})
        if os.environ.get("CLOWM_REPO_TOKEN"):
            body["token"] = os.environ["CLOWM_REPO_TOKEN"]
    else:
        body["workflow_version_id"] = config["workflow_version_id"]
    run["status"] = "SUBMITTING"
    save(run_dir, state)
    result = clowm.post(path, body)
    run["execution_id"] = result["execution_id"]
    run["status"] = result["status"]
    save(run_dir, state)
    print(f"{time.strftime('%F %T')} submitted {run['name']} as {run['execution_id']}", flush=True)


def cmd_submit(args):
    state = load(args.run_dir)
    with open(args.config) as f:
        config = json.load(f)
    show(state)
    if not args.yes:
        print(f"\nDry run. With --yes this uploads samplesheets to s3://{OUTPUT_BUCKET}/ and "
              f"submits the PLANNED runs to {CLOWM[config['clowm']]}")
        return
    clowm, s3 = Clowm(config["clowm"]), s3_client()
    endpoint_id = clowm.s3_endpoint_id()
    while True:
        refresh(clowm, args.run_dir, state)
        active = sum(r["status"] in ACTIVE for r in state["runs"])
        for run in state["runs"]:
            if run["status"] == "PLANNED" and active < args.max_runs:
                submit_run(clowm, s3, endpoint_id, args.run_dir, state, run, config, args.logs)
                active += 1
        if not active:
            samples = {s for r in state["runs"]
                       for b in r["batches"] for s in b["samples"]}
            missing = missing_samples(s3, state, samples)
            print(f"{len(samples) - len(missing)} of {len(samples)} samples have outputs", flush=True)
            state["round"] = state.get("round", 1) + 1
            if not missing or state["round"] > args.rounds:
                save(args.run_dir, state)
                write_missing(args.run_dir, missing)
                sys.exit(1 if missing else 0)
            found = object_sizes(s3, INPUT_BUCKET, [s + PROTEINS_SUFFIX for s in missing])
            add_runs(state, {s: found[s + PROTEINS_SUFFIX] for s in missing})
            save(args.run_dir, state)
            continue
        time.sleep(args.poll)


def write_missing(run_dir, missing):
    path = os.path.join(run_dir, "missing.txt")
    with open(path, "w") as f:
        f.writelines(s + "\n" for s in missing)
    print(f"{len(missing)} missing, listed in {path}")


def cmd_status(args):
    state = load(args.run_dir)
    refresh(Clowm(args.clowm), args.run_dir, state)
    show(state)


def cmd_check(args):
    state = load(args.run_dir)
    samples = list(dict.fromkeys(s for r in state["runs"] for b in r["batches"] for s in b["samples"]))
    write_missing(args.run_dir, missing_samples(s3_client(), state, samples))


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(required=True)

    p = sub.add_parser("plan")
    p.add_argument("run_dir")
    p.add_argument("samples", help="File with one sample per line")
    p.add_argument("--batch-gb", type=float, default=2.5)
    p.add_argument("--batches-per-run", type=int, default=10)
    p.add_argument("--prefix", default="v7", help=f"Output prefix in s3://{OUTPUT_BUCKET}")
    p.add_argument("--no-annotate", action="store_true")
    p.add_argument("--redo", action="store_true", help="Include samples that already have outputs")
    p.set_defaults(func=cmd_plan)

    p = sub.add_parser("submit")
    p.add_argument("run_dir")
    p.add_argument("config", help="JSON, see launcher/config.example.json")
    p.add_argument("--max-runs", type=int, default=5)
    p.add_argument("--rounds", type=int, default=2, help="Attempts per sample")
    p.add_argument("--poll", type=int, default=300, help="Seconds between polls")
    p.add_argument("--logs", action="store_true",
                   help=f"Save CLOWM logs in s3://{OUTPUT_BUCKET}/logs")
    p.add_argument("--yes", action="store_true")
    p.set_defaults(func=cmd_submit)

    p = sub.add_parser("status")
    p.add_argument("run_dir")
    p.add_argument("--clowm", choices=CLOWM, default="staging")
    p.set_defaults(func=cmd_status)

    p = sub.add_parser("check")
    p.add_argument("run_dir")
    p.set_defaults(func=cmd_check)

    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
