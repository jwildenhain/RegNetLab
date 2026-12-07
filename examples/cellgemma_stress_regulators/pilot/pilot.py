"""CellGemma pathway pilot: predicted single-knockdown responses for the tRNA-synthetase / stress-response genes (K562 decoder).

Follows the interface documented in the model card (prompt template, mean-shift baseline, ExpressionDecoder). Three input
conditions per knockdown:
  links     the gene's knowledge-graph sentence as the card prescribes
  symbol    the bare gene symbol
  shuffled  the same sentence structure with every gene other than the target replaced by a random gene

Every generation is appended to a JSON-lines file; re-running skips what is there.
"""
import argparse
import json
import os
import random
import sys
import time

os.environ.setdefault("HF_HUB_OFFLINE", "1")
os.environ.setdefault("USE_HUB_KERNELS", "NO")          # never fetch or run compiled third-party kernels from the Hub
os.environ.setdefault("HF_HUB_DISABLE_TELEMETRY", "1")

import numpy as np
import safetensors.torch
import torch
from torch import nn
from transformers import AutoModelForCausalLM, AutoTokenizer, BitsAndBytesConfig

PATHWAY = ("AARS CARS DARS EPRS FARSA FARSB GARS HARS IARS KARS LARS MARS NARS QARS RARS SARS TARS VARS WARS YARS "
           "ATF4 EIF2S1 EIF2B1 EIF2B2 EIF2B3 EIF2B4 EIF2B5 EIF2S2 EIF2S3").split()
PREAMBLE = ("Examine how the single-cell sample, captured in 'Source:', responds transcriptionally to the perturbation under the "
            "stated experimental conditions. You are given the dataset-wide average prediction in 'Mean Global prediction:' and you "
            "need to predict the residual from that mean to the true final expression.")


class ExpressionDecoder(nn.Module):
    def __init__(self, input_dim, hidden_dims, max_exp_arg=88.0):
        super().__init__()
        self.max_exp_arg = max_exp_arg
        self.bn0 = nn.BatchNorm1d(input_dim + 1)
        layers, d = [self.bn0], input_dim + 1
        for h in hidden_dims:
            layers += [nn.Linear(d, h), nn.ReLU()]
            d = h
        self.mlp = nn.Sequential(*layers, nn.Linear(d, 1))

    def forward(self, features, control_expression):
        eps, ctrl = 1e-6, control_expression.view(-1, 1)
        x = self.mlp(torch.cat([features, ctrl], dim=1))
        ctrl_safe = ctrl - torch.where(x >= 0, eps, -eps)
        exp_term = (x / ctrl_safe).clamp(max=self.max_exp_arg)
        neg_delta = ctrl_safe * (torch.exp(exp_term) - 1.0)
        return torch.where(x > 0, x, neg_delta) + eps


def top_genes(v, genes, k=1000):
    return " ".join([genes[i] for i in np.argsort(v)[::-1] if v[i] > 0][:k])


def describe(symbol, condition, kg, panel):
    if condition == "symbol":
        return f"Gene knockdown: {symbol}"
    sentence = kg[symbol].strip()
    if condition == "links":
        return f"Gene knockdown: {sentence}"
    rng = random.Random(f"shuffle-{symbol}")
    mapping = {}
    pool = [g for g in panel if g in kg]
    lines = []
    for line in sentence.split("\n"):
        words = line.split(" ")
        for i, w in enumerate(words):
            if w != symbol and w != "functional" and w in kg:
                mapping.setdefault(w, rng.choice(pool))
                words[i] = mapping[w]
        lines.append(" ".join(words))
    return "Gene knockdown: " + "\n".join(lines)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--model", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--genes", default="", help="comma separated (default: the whole set)")
    ap.add_argument("--set-file", default="", help="pathways.json; with --set, replaces the built-in tRNA-synthetase set")
    ap.add_argument("--set", default="")
    ap.add_argument("--batch", type=int, default=1, help="prompts generated together (left padded)")
    ap.add_argument("--conditions", default="links,symbol,shuffled")
    ap.add_argument("--cells", type=int, default=2)
    ap.add_argument("--bits", type=int, choices=[4, 8, 16], default=8)
    ap.add_argument("--gpu-gib", type=float, default=10.0)
    ap.add_argument("--max-new-tokens", type=int, default=8192)
    ap.add_argument("--prefill-chunk", type=int, default=0, help="read the prompts in chunks of this many tokens (less memory for large batches)")
    ap.add_argument("--mem-fraction", type=float, default=1.0, help="hard cap on this process's share of the GPU memory")
    a = ap.parse_args()
    if a.mem_fraction < 1.0:
        torch.cuda.set_per_process_memory_fraction(a.mem_fraction, 0)
    M = a.model
    global PATHWAY
    if a.set_file:
        PATHWAY = json.load(open(a.set_file))[a.set]["genes"]
    kg = json.load(open(f"{M}/kg_sentences.json"))
    controls = json.load(open(f"{M}/controls_sample.json"))["k562"]
    genes = [g.upper() for g in controls["genes"]]
    gidx = {g: i for i, g in enumerate(genes)}
    mean = {k.upper(): float(v) for k, v in json.load(open(f"{M}/decoders/k562/mean_delta_global.json")).items()}
    mean_vec = np.array([mean[g] for g in genes], dtype=np.float32)
    cfg = json.load(open(f"{M}/decoders/k562/config.json"))
    dec = ExpressionDecoder(cfg["input_dim"], cfg["hidden_dims"])
    dec.load_state_dict(safetensors.torch.load_file(f"{M}/decoders/k562/model.safetensors"))
    dec.eval()

    def current(g):
        return g if g in gidx and g in kg else (g + "1" if g + "1" in gidx and g + "1" in kg else None)

    wanted = [g for g in (a.genes.split(",") if a.genes else PATHWAY) if g]
    panel_names = {g: current(g) for g in PATHWAY if current(g)}
    done = set()
    if os.path.exists(a.out):
        for line in open(a.out):
            r = json.loads(line)
            done.add((r["gene"], r["condition"], r["cell"]))
    jobs = [(g, c, i) for i in range(a.cells) for g in wanted for c in a.conditions.split(",")
            if current(g) and (g, c, i) not in done]
    print(f"{len(jobs)} generations to do ({len(done)} already stored)", flush=True)
    if not jobs:
        return

    tok = AutoTokenizer.from_pretrained(M, local_files_only=True)
    kw = dict(local_files_only=True, dtype=torch.bfloat16)
    if a.bits in (4, 8):
        kw["quantization_config"] = (BitsAndBytesConfig(load_in_8bit=True, llm_int8_enable_fp32_cpu_offload=True) if a.bits == 8 else
                                     BitsAndBytesConfig(load_in_4bit=True, bnb_4bit_quant_type="nf4", bnb_4bit_compute_dtype=torch.bfloat16))
    t = time.time()
    model = AutoModelForCausalLM.from_pretrained(M, device_map="auto", max_memory={0: f"{a.gpu_gib}GiB", "cpu": "40GiB"}, **kw).eval()
    dmap = getattr(model, "hf_device_map", {})
    print(f"model loaded in {time.time() - t:.0f}s; modules on CPU: {[k for k, v in dmap.items() if v == 'cpu'][:8]}", flush=True)
    import collections
    print("modules per device:", dict(collections.Counter(str(v) for v in dmap.values())), flush=True)
    bytes_on = collections.Counter()
    for p_ in model.parameters():
        bytes_on[str(p_.device.type)] += p_.numel() * p_.element_size()
    print("parameter GiB per device:", {k: round(v / 2**30, 2) for k, v in bytes_on.items()}, "attention:", model.config._attn_implementation, flush=True)
    print(f"GPU memory allocated: {torch.cuda.memory_allocated() / 2**30:.1f} GiB", flush=True)
    eot = tok.convert_tokens_to_ids("<turn|>")

    tok.padding_side = "left"
    n = 0
    for b in range(0, len(jobs), a.batch):
        group = jobs[b:b + a.batch]
        prompts, cells = [], []
        for g, cond, cell in group:
            ctrl = np.array(controls["cells"][cell]["expression"], dtype=np.float32)
            base = np.maximum(0.0, ctrl + mean_vec)
            cells.append((ctrl, base))
            prompt = (f"{PREAMBLE}\n\n{describe(current(g), cond, kg, genes)}\n\n"
                      f"Source: {top_genes(ctrl, genes)}\n\nMean Global prediction: {top_genes(base, genes)}\nTarget: ")
            prompts.append(f"<bos><|turn>user\n{prompt}<turn|>\n<|turn>model\n")
        inputs = tok(prompts, return_tensors="pt", add_special_tokens=False, padding=True).to(model.device)
        torch.manual_seed(1000 + b)
        t = time.time()
        with torch.no_grad():
            out = model.generate(**inputs, max_new_tokens=a.max_new_tokens, do_sample=True, temperature=0.7,
                                 pad_token_id=tok.pad_token_id, eos_token_id=[tok.eos_token_id, eot],
                                 **({"prefill_chunk_size": a.prefill_chunk} if a.prefill_chunk else {}))
        print(f"  batch of {len(group)}: {time.time() - t:.0f}s wall, {out.shape[1] - inputs['input_ids'].shape[1]} steps, "
              f"peak GPU {torch.cuda.max_memory_allocated() / 2**30:.1f} GiB", flush=True)
        secs = (time.time() - t) / len(group)
        width = inputs["input_ids"].shape[1]
        for row, ((g, cond, cell), (ctrl, base)) in enumerate(zip(group, cells)):
            n += 1
            sym = current(g)
            new = out[row, width:]
            stop = [k for k, v in enumerate(new.tolist()) if v in (tok.eos_token_id, eot, tok.pad_token_id)]
            new = new[:stop[0]] if stop else new
            text = tok.decode(new, skip_special_tokens=True).strip()
            words = text.split()
            up = list(dict.fromkeys(w[1:].upper() for w in words if w.startswith("+") and w[1:].upper() in gidx))
            down = list(dict.fromkeys(w[1:].upper() for w in words if w.startswith("-") and w[1:].upper() in gidx))
            resid = np.zeros_like(base)
            if up or down:
                feats, vals, idxs = [], [], []
                for is_up, lst in ((1.0, up), (0.0, down)):
                    for rank, name in enumerate(lst):
                        feats.append([is_up, float(rank), float(len(up)), float(len(down))] + [0.0] * 7 + [1.0])
                        vals.append(base[gidx[name]])
                        idxs.append(gidx[name])
                with torch.no_grad():
                    resid[idxs] = dec(torch.tensor(feats), torch.tensor(np.array(vals))).numpy().flatten()
            rec = {"gene": g, "symbol": sym, "condition": cond, "cell": cell, "seconds": round(secs, 1), "batch": len(group),
                   "prompt_tokens": int(inputs["attention_mask"][row].sum()), "new_tokens": int(len(new)),
                   "hit_limit": bool(len(new) >= a.max_new_tokens), "n_up": len(up), "n_down": len(down), "bits": a.bits,
                   "residual": {p: float(resid[gidx[s]]) for p, s in panel_names.items()},
                   "delta": {p: float(base[gidx[s]] + resid[gidx[s]] - ctrl[gidx[s]]) for p, s in panel_names.items()},
                   "listed": {p: ("up" if s in up else "down" if s in down else "") for p, s in panel_names.items()},
                   "resid_all": {name: round(float(resid[gidx[name]]), 5) for name in up + down},
                   "text": text}
            with open(a.out, "a") as fh:
                fh.write(json.dumps(rec) + "\n")
            shown = sum(1 for v in rec["listed"].values() if v)
            print(f"[{n}/{len(jobs)}] {g:8s} {cond:8s} cell {cell}: {secs:6.1f}s, prompt {rec['prompt_tokens']}, new {rec['new_tokens']}"
                  f"{' (limit)' if rec['hit_limit'] else ''}, up {len(up)} down {len(down)}, set genes listed {shown}, own: {rec['listed'].get(g) or '-'}", flush=True)


if __name__ == "__main__":
    main()
