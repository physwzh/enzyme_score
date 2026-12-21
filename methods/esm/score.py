import argparse
import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from common.backend_utils import resolve_env_executable
from common.method_utils import add_row, finish, initialize

METHOD = "esm"
SCORE = "esm2_nll"


def load_esm_model(model_name, device):
    import esm
    model, alphabet = esm.pretrained.load_model_and_alphabet(model_name)
    return model.eval().to(device), alphabet


def esm_nll_with_model(sequence, model, alphabet, device):
    import torch
    _, _, tokens = alphabet.get_batch_converter()([("sequence", sequence)])
    tokens = tokens.to(device)
    with torch.no_grad():
        log_probs = torch.log_softmax(model(tokens, repr_layers=[])["logits"], dim=-1)
        targets = tokens[0, 1:1 + len(sequence)]
        selected = log_probs[0, 1:1 + len(sequence), :].gather(-1, targets.unsqueeze(-1)).squeeze(-1)
        return float((-selected).mean().item())


def esm_nll(sequence, model_name="esm2_t33_650M_UR50D", device="cpu"):
    model, alphabet = load_esm_model(model_name, device)
    return esm_nll_with_model(sequence, model, alphabet, device)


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
        backend = ctx["backend"]
        model_name = backend.get("model_name") or "esm2_t33_650M_UR50D"
        executable = resolve_env_executable(backend.get("env"))
        if not args.dry_run:
            if not executable:
                raise ValueError(f"environment not found: {backend.get('env')}")
            if not os.path.samefile(executable, sys.executable):
                os.execv(executable, [executable, str(Path(__file__).resolve()), *sys.argv[1:]])
        model, alphabet = (None, None) if args.dry_run else load_esm_model(model_name, backend.get("device", "cpu"))
        rows = []
        for variant in ctx["variants"].to_dict("records"):
            seq = variant.get("sequence", "")
            if not seq:
                add_row(rows, variant, METHOD, SCORE, status="missing", reason="missing_sequence", provenance=ctx["provenance"])
            elif args.dry_run:
                add_row(rows, variant, METHOD, SCORE, status="skipped", reason="dry_run", provenance=ctx["provenance"])
            else:
                value = esm_nll_with_model(seq, model, alphabet, backend.get("device", "cpu"))
                add_row(rows, variant, METHOD, SCORE, value, "ok", "", ctx["provenance"])
        finish(args.out_dir, ctx, rows, args.dry_run, {"model_name": model_name, "device": backend.get("device", "cpu")})
        return 0
    except Exception as exc:
        print(f"{METHOD}: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
