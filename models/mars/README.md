# MARS model

`mars.onnx` is the neural network of MARS (Morphology-Aware RFI Segmentation, [arXiv:2608.05546](https://arxiv.org/abs/2608.05546)) with its trained weights, in ONNX form. AstroAccelerate builds a TensorRT engine from it on first use. See `wiki/mars_rfi_mitigation.md`.

## Where it comes from

* Repository: [github.com/Haalandspring/MARS](https://github.com/Haalandspring/MARS), commit `7aff60a`.
* Checkpoint: `artifacts/checkpoints/mars-paper-historical/best_f1.pt`, the checkpoint of the MARS paper (sha256 `3acf3997bd83a8836e512974a2093bce319ede7f47ce3868757df545c4bd69a4`).
* Export: with the exporter of that repository (`src/mars_rfi/export_tensorrt.py`) and the settings of its `config.json`: half precision, opset 18, patches of 512 x 512, a free batch size. PyTorch 2.11.0 was used. The exported file has sha256 `395f4da45915f261817a99c6376bc3244e164b69bbb080ba0e0e5a806671c958`.
* The exporter stores a Python stack trace on every node. This debugging information was removed. The graph and the weights were checked to be unchanged.

The result is `mars.onnx`: 570,683 bytes, sha256 `08b5b713d19492b91397d4ca7b90f3eedd06f25bbfe64423fc4f761cf935e6f5`.

## Making it again

In a clone of the MARS repository at the commit above, with its requirements installed and a GPU:

    python -c "import sys; sys.path.insert(0, 'src'); from mars_rfi.export_tensorrt import main; main(['--checkpoint', 'artifacts/checkpoints/mars-paper-historical/best_f1.pt', '--batch-size', '64', '--output-dir', 'onnx_export', '--keep-onnx'])"

This writes `onnx_export/best_f1_trt_shape_unet_fp16_iofp16_bs64.onnx` (and an engine that is not needed here). Then, with that file copied to `exported.onnx`:

    import onnx

    model = onnx.load("exported.onnx")
    del model.metadata_props[:]
    model.doc_string = ""
    graph = model.graph
    graph.doc_string = ""
    for group in (graph.node, graph.value_info, graph.input, graph.output, graph.initializer):
        for item in group:
            del item.metadata_props[:]
            item.doc_string = ""
    onnx.save(model, "mars.onnx")

With PyTorch 2.11.0 and onnx 1.21.0 this gave the two checksums above.

## What is in it

| | |
|---|---|
| Input | `input`, half precision, shape (batch, 1, 512, 512): a patch of 512 channels by 512 time samples, normalised and compressed with tanh |
| Output | `output`, half precision, same shape: one value per sample; zero or more means RFI |
| Network | The U-Net of the MARS paper (`TRTShapeUNet512`), 70 nodes of the types Conv, Relu, Add, Concat, Resize and Shape |

## Using another model

Another ONNX file can be given with the keyword `mars_model <path>` in the input file. It must have one half-precision input named `input` and one half-precision output named `output` with the shapes above. Only the model in this directory has been compared with the reference implementation.

## Licence

MARS is under the MIT licence, Copyright (c) 2026 Leo. The full text is in `LICENSE` in this directory. It applies to `mars.onnx` and to the code in AstroAccelerate that is ported from the MARS repository (`src/aa_mars.cu`, `include/aa_mars.hpp`).
