import argparse
import json
import os
import time

import pandas as pd
import torch
from transformers import AutoTokenizer, EsmForMaskedLM

STANDARD_AAS = list("ACDEFGHIKLMNPQRSTVWY")
KEY_COLS = ["file_folder", "protein_folder_name", "chain"]
ESM2_MODELS = {
    "8M": "facebook/esm2_t6_8M_UR50D",
    "35M": "facebook/esm2_t12_35M_UR50D",
    "150M": "facebook/esm2_t30_150M_UR50D",
    "650M": "facebook/esm2_t33_650M_UR50D",
    "3B": "facebook/esm2_t36_3B_UR50D",
}


def calculate_esm_frustration(sequence, esm_model, esm_tokenizer, batch_size=16):
    L = len(sequence)
    current_device = next(esm_model.parameters()).device
    aa_tokens = [esm_tokenizer.convert_tokens_to_ids(aa) for aa in STANDARD_AAS]

    masked_sequences = [sequence[:i] + "<mask>" + sequence[i + 1:] for i in range(L)]

    all_aa_logits = []
    for start_idx in range(0, L, batch_size):
        end_idx = min(start_idx + batch_size, L)
        inputs = esm_tokenizer(masked_sequences[start_idx:end_idx], return_tensors="pt", padding=True).to(current_device)
        with torch.no_grad():
            logits = esm_model(**inputs).logits
        for local_idx, global_idx in enumerate(range(start_idx, end_idx)):
            all_aa_logits.append(logits[local_idx, global_idx + 1][aa_tokens].float())

    aa_logits = torch.stack(all_aa_logits, dim=0)
    energies = -torch.log_softmax(aa_logits, dim=-1)

    row_indices = torch.arange(L, device=current_device)
    native_indices = torch.tensor([STANDARD_AAS.index(aa) for aa in sequence], dtype=torch.long, device=current_device)
    E_nat = energies[row_indices, native_indices]

    decoy_mask = torch.ones_like(energies, dtype=torch.bool)
    decoy_mask[row_indices, native_indices] = False
    decoy_energies = energies[decoy_mask].view(L, 19)
    mu_decoy = decoy_energies.mean(dim=-1)

    F_ESM = E_nat - mu_decoy
    return F_ESM.cpu().tolist()


def parse_args():
    parser = argparse.ArgumentParser(description="Compute residue-level ESM frustration for sequences in a CSV.")
    parser.add_argument("--input", required=True, help="CSV with columns file_folder, protein_folder_name, chain, seq_length, sequence")
    parser.add_argument("--output", default="residue_esm_frustration.csv",
                        help="Output CSV; if it exists, new model columns are added to it and finished columns are kept")
    parser.add_argument("--legacy-model", default="650M",
                        help="Model that produced the old 'esm_frustration' column in an existing output (renamed to esm2_<legacy-model>)")
    parser.add_argument("--models", nargs="+", default=["8M", "35M", "150M", "650M"],
                        help=f"ESM-2 sizes ({', '.join(ESM2_MODELS)}) or HF names / local paths")
    parser.add_argument("--model-dir", default=None,
                        help="Folder with pre-downloaded models, e.g. <model-dir>/esm2_t33_650M_UR50D")
    parser.add_argument("--batch-size", type=int, default=16)
    parser.add_argument("--max-len", type=int, default=1022)
    parser.add_argument("--save-every", type=int, default=50, help="Checkpoint the CSV every N proteins")
    parser.add_argument("--fp16", action="store_true", help="Run the model in half precision (GPU only)")
    return parser.parse_args()


def resolve_model(name, model_dir):
    hf_name = ESM2_MODELS.get(name, name)
    column = f"esm2_{name}" if name in ESM2_MODELS else f"esm_{os.path.basename(os.path.normpath(name))}"
    if model_dir is not None and name in ESM2_MODELS:
        local_path = os.path.join(model_dir, hf_name.split("/")[-1])
        if os.path.isdir(local_path):
            return local_path, column
    return hf_name, column


def save_csv(df, path):
    tmp_path = path + ".tmp"
    df.to_csv(tmp_path, index=False)
    os.replace(tmp_path, path)


def main():
    args = parse_args()

    output_path = args.output
    if os.path.abspath(output_path) == os.path.abspath(args.input):
        raise ValueError("--output must be different from --input")
    skipped_path = os.path.splitext(output_path)[0] + "_skipped.csv"
    os.makedirs(os.path.dirname(os.path.abspath(output_path)), exist_ok=True)

    str_cols = {"protein_folder_name": str, "chain": str}
    df = pd.read_csv(args.input, dtype=str_cols)
    if os.path.exists(output_path):
        existing = pd.read_csv(output_path, dtype=str_cols)
        legacy_column = f"esm2_{args.legacy_model}"
        if "esm_frustration" in existing.columns and legacy_column not in existing.columns:
            existing = existing.rename(columns={"esm_frustration": legacy_column})
            print(f"Renamed existing 'esm_frustration' column to '{legacy_column}'", flush=True)
        score_cols = [c for c in existing.columns if c not in df.columns]
        df = df.merge(existing[KEY_COLS + score_cols], on=KEY_COLS, how="left", validate="one_to_one")
        print(f"Loaded existing results from {output_path}: {score_cols}", flush=True)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    skipped = []

    for name in args.models:
        model_path, column = resolve_model(name, args.model_dir)
        df[column] = df[column].astype(object) if column in df.columns else pd.Series([None] * len(df), dtype=object)
        todo_idx = df.index[df[column].isna()].tolist()
        print(f"[{column}] {len(df) - len(todo_idx)} already done, {len(todo_idx)} to run", flush=True)
        if not todo_idx:
            continue

        print(f"[{column}] Loading {model_path} on {device}...", flush=True)
        tokenizer = AutoTokenizer.from_pretrained(model_path)
        model = EsmForMaskedLM.from_pretrained(model_path, use_safetensors=True)
        if args.fp16 and device.type == "cuda":
            model = model.half()
        model = model.to(device).eval()

        for n, idx in enumerate(todo_idx, start=1):
            row = df.loc[idx]
            seq = row["sequence"]
            t0 = time.time()
            try:
                if len(seq) > args.max_len:
                    raise ValueError(f"sequence length {len(seq)} > {args.max_len}")
                bad = sorted(set(seq) - set(STANDARD_AAS))
                if bad:
                    raise ValueError(f"non-standard residues {bad}")
                scores = calculate_esm_frustration(seq, model, tokenizer, batch_size=args.batch_size)
            except Exception as e:
                skipped.append({"model": column, **{k: row[k] for k in KEY_COLS}, "seq_length": len(seq), "reason": str(e)})
                print(f"[{column}] [{n}/{len(todo_idx)}] SKIP {row['file_folder']}/{row['protein_folder_name']}: {e}", flush=True)
                continue

            df.at[idx, column] = json.dumps(scores)
            print(f"[{column}] [{n}/{len(todo_idx)}] {row['file_folder']}/{row['protein_folder_name']} L={len(seq)} {time.time() - t0:.1f}s", flush=True)
            if n % args.save_every == 0:
                save_csv(df, output_path)

        save_csv(df, output_path)
        del model, tokenizer
        if device.type == "cuda":
            torch.cuda.empty_cache()

    if skipped:
        pd.DataFrame(skipped).to_csv(skipped_path, index=False)
    print(f"Finished. Skipped {len(skipped)}. Output: {output_path}", flush=True)


if __name__ == "__main__":
    main()
