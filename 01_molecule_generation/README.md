# Molecular generation and preparation

`src/` contains structure preparation, chemical identity and adapter code for the two generation backends:

- **Peptide2Mol** — pocket-conditioned generation from a peptide-bound receptor.
- **REINVENT4** — molecule expansion/decoration around a reviewed core.

Both are invoked through the workbench (`00_workbench/pipeline_bridge.py`) as real subprocesses. The repository does not bundle model weights; `deployment/fetch_generation_models.py` restores the pinned sources and weights, and `deployment/apply_vendor_patches.py` applies the recorded upstream patches.

```bash
PYTHONPATH=. python -m pytest tests -q
```

The tests exercise preparation, chemistry, sampling accounting and adapter contracts without launching model inference. Model availability is reported by the workbench's environment diagnostics.
