# HCPA-NM-CXR

Reproducibility code for HCPA-NM-CXR, a multimodal chest X-ray dataset for thoracic reporting worklist prioritization by HCPA, NeuralMind, and UNICAMP.

## Installation

From the repository root, with [uv](https://docs.astral.sh/uv/):

```bash
uv sync
```

## Environment variables

Create a `.env` file in the repository root. `CONSENSUS_USERNAMES` is a JSON list.

```bash
MONGO_HOST=localhost
MONGO_PORT=27017
MONGO_USERNAME=
MONGO_PASSWORD=

CONSENSUS_USERNAMES='["user1","user2"]'

ORTHANC_BASE_URL=http://localhost:8042
ORTHANC_USERNAME=
ORTHANC_PASSWORD=
```

## Create the dataset

```bash
./run.sh
```

That script runs:

```bash
uv run get_consensus_annotations.py
uv run get_consensus_images.py
uv run create_dataset_metadata_files.py
```

1. `get_consensus_annotations.py` reads the annotations from MongoDB and writes the consensus to `analytics/consensus_annotations.json`. A study is included only when it has at least three annotations and one priority has a strict majority. Studies listed in `pii_in_images.json` are left out.
2. `get_consensus_images.py` downloads the DX/CR images for those studies from Orthanc and stores them in `dataset/dicoms/{patient_id}/{accession_number}/`.
3. `create_dataset_metadata_files.py` writes `dataset/metadata.csv` and `dataset/per_annotator_priorities.csv`. When a study is listed in `clinical_info_overrides.json`, its clinical text is replaced by that override.

## Dataset metrics

These commands read only the files in `dataset/`:

```bash
uv run calculate_dataset_metrics.py
uv run count_dicom_views.py
```

`calculate_dataset_metrics.py` prints study, image, priority, age, sex, and reader-agreement counts from `dataset/metadata.csv` and `dataset/per_annotator_priorities.csv`. It also writes the agreement charts to `graphs/`. `count_dicom_views.py` summarizes view orientation, acquisition dates, and equipment from `dataset/dicoms/`.
