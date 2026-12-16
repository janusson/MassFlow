# Post-v0.1 Development Roadmap

> **Archived research proposals — not an active roadmap (2026-12-08).** These proposals are retained for historical reference only. They do not authorize work or represent shipped features. The owner has frozen the [1.0 product scope and stop condition](https://github.com/janusson/MassFlow/blob/main/AGENTS.md#0-owner-approved-product-vision-and-completion-boundary-2026-12-08). Finish and qualify 1.0, then stop active development. No automatic post-1.0 feature work.

## 1. Satellite Repository Integration (`massflow-ml`)
To maintain the lightweight nature of the core `MassFlow` package, heavy machine learning dependencies (e.g., TensorFlow, PyTorch, Gensim) will be isolated.
*   Establish a dedicated `massflow-ml` repository.
*   Migrate advanced models like `Spec2Vec` and `MS2DeepScore` to this satellite repository.
*   Define a stable API boundary so the core orchestrator can seamlessly route queries to external ML engines when they are installed.

## 2. Advanced Storage Architecture
The current SQLite-based storage is highly reliable but faces performance bottlenecks when scaling to tens of millions of spectra.
*   Transition spectral array storage from SQLite BLOBs to chunked, cloud-native formats like **Zarr** or **N5**.
*   This will enable highly parallelized, distributed similarity searches directly against cloud storage without requiring full library downloads.

## 3. Real-Time Instrumentation & Networking
MassFlow is currently designed as a post-acquisition data analysis tool.
*   Deploy **gRPC-based streaming APIs**.
*   This will allow mass spectrometers to stream spectra directly to MassFlow during acquisition, enabling real-time structural annotation and instrument feedback (e.g., dynamic exclusion or targeted acquisition triggers).

## 4. Algorithmic Expansion
Future updates will explore cutting-edge computational chemistry techniques to expand beyond direct spectral matching.
*   **Generative Spectral Augmentation:** Using generative models to simulate MS2 spectra for novel compounds missing from standard libraries, expanding the search space.
*   **Differentiable Physics-Informed Neural Networks (PINNs):** Integrating known physical fragmentation rules into deep learning architectures to improve the accuracy and explainability of structural elucidation.
