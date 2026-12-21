import argparse
import io
import json
import shutil
import tarfile
import time
import urllib.parse
import urllib.request
import sys
import subprocess
import tempfile
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from common.io_utils import read_csv, resolve_path
from common.method_utils import add_row, finish, initialize, required_backend

METHOD = "pssm"
SCORE = "pssm_delta"
AA = "ARNDCQEGHILKMFPSTWYV"


def parse_pssm_with_wt(path):
    matrix = {}
    wt_residues = {}
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            fields = line.split()
            if len(fields) < 22 or not fields[0].isdigit() or fields[1] not in AA:
                continue
            try:
                values = [int(x) for x in fields[2:22]]
            except ValueError:
                continue
            position = int(fields[0])
            matrix[position] = {aa: value for aa, value in zip(AA, values)}
            wt_residues[position] = fields[1]
    if not matrix:
        raise ValueError("no PSSM positions parsed")
    return matrix, wt_residues


def parse_pssm_matrix(path):
    return parse_pssm_with_wt(path)[0]


def mutations(text):
    result = []
    for token in (text or "").replace(",", " ").split():
        if len(token) >= 3:
            try:
                result.append((int(token[1:-1]), token[0], token[-1]))
            except ValueError:
                return [(0, "?", "?")]
    return result


def score_one(matrix, sequence, mutation_text, wt_residues=None):
    total = 0
    for pos, wt, alt in mutations(mutation_text):
        if pos < 1 or pos > len(sequence):
            return None, "pssm_position_out_of_range"
        if wt not in AA or alt not in AA:
            return None, "unsupported_amino_acid"
        if pos not in matrix:
            return None, "pssm_position_missing"
        if (wt_residues.get(pos) if wt_residues is not None else sequence[pos - 1]) != wt:
            return None, "pssm_wt_mismatch"
        total += matrix[pos][alt] - matrix[pos][wt]
    return float(total), ""


def fetch_colabfold_a3m(sequence, out_a3m_path, api_url="https://api.colabfold.com", timeout=60, poll_interval=5, max_polls=60):
    base = api_url.rstrip("/")
    data = urllib.parse.urlencode({"q": f">101\n{sequence}\n", "mode": "env"}).encode()
    with urllib.request.urlopen(f"{base}/ticket/msa", data=data, timeout=timeout) as response:
        ticket = json.load(response)
    ticket_id = ticket.get("id")
    if not ticket_id:
        raise ValueError(f"ColabFold ticket has no id: {ticket}")
    ticket_id = urllib.parse.quote(str(ticket_id), safe="")
    for attempt in range(max_polls):
        with urllib.request.urlopen(f"{base}/ticket/{ticket_id}", timeout=timeout) as response:
            status = json.load(response).get("status")
        if status == "COMPLETE":
            break
        if status == "ERROR":
            raise RuntimeError("ColabFold MSA request failed")
        if attempt + 1 < max_polls:
            time.sleep(poll_interval)
    else:
        raise TimeoutError("ColabFold MSA request did not complete")
    with urllib.request.urlopen(f"{base}/result/download/{ticket_id}", timeout=timeout) as response:
        archive = response.read()
    with tarfile.open(fileobj=io.BytesIO(archive), mode="r:gz") as tar:
        members = [member for member in tar.getmembers() if member.isfile() and member.name.endswith(".a3m")]
        if not members:
            raise ValueError("ColabFold archive contains no A3M file")
        member = next((item for item in members if Path(item.name).name == "uniref.a3m"), members[0])
        content = tar.extractfile(member).read().replace(b"\x00", b"").replace(b"\r\n", b"\n")
    out = Path(out_a3m_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_bytes(content)


def reference_sequence(ctx, target_id, target):
    fasta = target.get("reference_fasta", "")
    if fasta:
        path = resolve_path(fasta, ctx["plan_dir"])
        if path.is_file():
            return "".join(line.strip() for line in path.read_text(encoding="utf-8").splitlines() if not line.startswith(">"))
    variants = ctx.get("reference_variants", ctx["variants"])
    for variant in variants.to_dict("records"):
        if variant.get("target_id") == target_id and str(variant.get("is_reference", "")).lower() in ("true", "1", "yes"):
            if variant.get("sequence"):
                return variant["sequence"]
    return ""


def scorer(ctx, dry_run):
    backend = ctx["backend"]
    required_backend(backend, [], dry_run)
    rows = []
    for variant in ctx["variants"].to_dict("records"):
        target_id = variant.get("target_id")
        target = ctx["target_map"].get(target_id, {})
        pssm = target.get("pssm_path", "")
        msa = target.get("msa_path", "")
        path = resolve_path(pssm, ctx["plan_dir"]) if pssm else None
        if dry_run:
            add_row(rows, variant, METHOD, SCORE, status="skipped", reason="dry_run", provenance=ctx["provenance"])
            continue
        if path is None or not path.is_file():
            tools_dir = Path(backend.get("tools_dir") or Path(__file__).resolve().parent / "tools").expanduser()
            covfilter = backend.get("msa_covfilter") or str(tools_dir / "MSA_CovFilter")
            converter = backend.get("msa_to_pssm") or str(tools_dir / "MSA_To_PSSM")
            msa_path = resolve_path(msa, ctx["plan_dir"]) if msa else None
            cache_path = Path(ctx["out_dir"]) / "pssm" / f"{target_id}.pssm"
            cache_source = cache_path.with_suffix(".source.json")
            supplied_msa = msa_path is not None and msa_path.is_file()
            source = str(msa_path.resolve()) if supplied_msa else "colabfold_api"
            try:
                cached_source = json.loads(cache_source.read_text(encoding="utf-8"))
            except (OSError, ValueError):
                cached_source = None
            if cache_path.is_file() and cached_source == source:
                path = cache_path
            else:
                if not covfilter or not converter:
                    add_row(rows, variant, METHOD, SCORE, status="missing", reason="missing_pssm_tools", provenance=ctx["provenance"])
                    continue
                if msa_path is None or not msa_path.is_file():
                    if backend.get("msa_source", "colabfold_api") != "colabfold_api":
                        add_row(rows, variant, METHOD, SCORE, status="missing", reason="missing_msa_path", provenance=ctx["provenance"])
                        continue
                    msa_path = Path(ctx["out_dir"]) / "msa" / f"{target_id}.a3m"
                    if not msa_path.is_file():
                        sequence = reference_sequence(ctx, target_id, target)
                        if not sequence:
                            add_row(rows, variant, METHOD, SCORE, status="missing", reason="missing_reference_sequence", provenance=ctx["provenance"])
                            continue
                        fetch_colabfold_a3m(sequence, msa_path, api_url=backend.get("colabfold_api_url") or "https://api.colabfold.com")
                cache_path.parent.mkdir(parents=True, exist_ok=True)
                with tempfile.TemporaryDirectory() as tmp:
                    cleaned = Path(tmp) / "cleaned.a3m"
                    cleaned.write_bytes(msa_path.read_bytes().replace(b"\x00", b"").replace(b"\r\n", b"\n"))
                    generated = Path(tmp) / "rebuilt.pssm"
                    filtered = Path(tmp) / "filtered.msa"
                    subprocess.run([covfilter, str(cleaned), str(filtered), "80"], check=True, capture_output=True, text=True)
                    subprocess.run([converter, "-I", str(filtered), "-o", str(generated), "-C", "8", "-c", "10000"], check=True, capture_output=True, text=True)
                    shutil.move(str(generated), str(cache_path))
                cache_source.write_text(json.dumps(source), encoding="utf-8")
                path = cache_path
        try:
            matrix, wt_residues = parse_pssm_with_wt(path)
            value, reason = score_one(matrix, variant.get("sequence", ""), variant.get("mutations", ""), wt_residues)
            add_row(rows, variant, METHOD, SCORE, value if value is not None else "", "ok" if value is not None else "missing", reason, ctx["provenance"])
        except Exception as exc:
            add_row(rows, variant, METHOD, SCORE, status="missing", reason=f"pssm_parse_error:{exc}", provenance=ctx["provenance"])
    return rows, {"backend": "pssm"}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--plan", required=True)
    parser.add_argument("--config", required=True)
    parser.add_argument("--out-dir", required=True)
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()
    try:
        ctx = initialize(METHOD, args, [SCORE])
        ctx["method"] = METHOD
        ctx["out_dir"] = args.out_dir
        ctx["reference_variants"] = read_csv(resolve_path(ctx["plan"]["inputs"]["variants"], ctx["plan_dir"]))
        rows, command = scorer(ctx, args.dry_run)
        finish(args.out_dir, ctx, rows, args.dry_run, command)
        return 0
    except Exception as exc:
        print(str(exc), file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
