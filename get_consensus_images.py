import io
import threading
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass
from pathlib import Path

import httpx2
from pydicom import dcmread
from pydicom.dataset import FileDataset
from pydicom.uid import JPEG2000Lossless
from pymongo import MongoClient
from tqdm import tqdm

from schemas import ConsensusStudy, ListOfConsensusAnnotations, ListOfConsensusStudies
from settings import settings

DICOM_MODALITIES = {"DX", "CR"}
HTTP_CONCURRENCY = 16
HTTP_ATTEMPTS = 5
DATASET_ROOT = Path(__file__).resolve().parent / "dataset"
ANALYTICS_ROOT = Path(__file__).resolve().parent / "analytics"
OUTPUT_ROOT = DATASET_ROOT / "dicoms"
COMPRESS_LOCK = threading.Lock()

tqdm.set_lock(threading.RLock())


def get_consensus_studies(
    db: MongoClient, consensus_annotations_path: str | Path
) -> list[ConsensusStudy]:
    consensus_annotations = ListOfConsensusAnnotations.validate_json(
        Path(consensus_annotations_path).read_bytes()
    )
    hashed_accession_numbers = [
        annotation.hashed_accession_number for annotation in consensus_annotations
    ]
    cursor = db["prioscan"]["studies"].find(
        {
            "hashed_accession_number": {"$in": hashed_accession_numbers},
            "stage": "dataset",
        },
        {"_id": 0, "hashed_accession_number": 1, "hashed_patient_id": 1},
    )
    return ListOfConsensusStudies.validate_python(list(cursor))


@dataclass(frozen=True)
class DicomDownload:
    instance_id: str
    destination: Path


def download_consensus_dicoms(studies: list[ConsensusStudy]) -> None:
    auth = httpx2.BasicAuth(
        username=settings.orthanc_username,
        password=settings.orthanc_password.get_secret_value(),
    )
    limits = httpx2.Limits(
        max_connections=HTTP_CONCURRENCY,
        max_keepalive_connections=0,
    )
    with httpx2.Client(
        base_url=settings.orthanc_base_url,
        auth=auth,
        timeout=300.0,
        limits=limits,
        headers={"Connection": "close"},
    ) as client:
        with ThreadPoolExecutor(max_workers=HTTP_CONCURRENCY) as pool:
            downloads = collect_dicom_downloads(pool, client, studies)
            pending = [download for download in downloads if not download.destination.exists()]
            with tqdm(
                total=len(downloads),
                initial=len(downloads) - len(pending),
                desc="imagens",
                unit="imagem",
            ) as progress:
                futures = [
                    pool.submit(save_dicom, client, download, progress) for download in pending
                ]
                for future in as_completed(futures):
                    future.result()


def collect_dicom_downloads(
    pool: ThreadPoolExecutor,
    client: httpx2.Client,
    studies: list[ConsensusStudy],
) -> list[DicomDownload]:
    with tqdm(total=len(studies), desc="estudos", unit="estudo") as progress:
        futures = [pool.submit(collect_study, client, study, progress) for study in studies]
        grouped_downloads = [future.result() for future in as_completed(futures)]
    return [download for study_downloads in grouped_downloads for download in study_downloads]


def collect_study(
    client: httpx2.Client,
    study: ConsensusStudy,
    progress: tqdm,
) -> list[DicomDownload]:
    instance_ids = find_instance_ids(client, study.hashed_accession_number)
    progress.update(1)
    study_dir = OUTPUT_ROOT / study.hashed_patient_id / study.hashed_accession_number
    return [
        DicomDownload(instance_id, study_dir / f"{index}.dcm")
        for index, instance_id in enumerate(instance_ids)
    ]


def save_dicom(client: httpx2.Client, download: DicomDownload, progress: tqdm) -> None:
    dataset = download_instance(client, download.instance_id)
    download.destination.parent.mkdir(parents=True, exist_ok=True)
    write_compressed_dicom(dataset, download.destination)
    progress.update(1)


def request_with_retries(client: httpx2.Client, method: str, url: str, **kwargs) -> httpx2.Response:
    for attempt in range(HTTP_ATTEMPTS):
        try:
            response = client.request(method, url, **kwargs)
            response.raise_for_status()
            return response
        except httpx2.TransportError:
            if attempt == HTTP_ATTEMPTS - 1:
                raise
            time.sleep(0.5 * 2**attempt)
    raise RuntimeError(f"request failed: {method} {url}")


def find_instance_ids(client: httpx2.Client, hashed_accession_number: str) -> list[str]:
    response = request_with_retries(
        client,
        "POST",
        "/tools/find",
        json={
            "Level": "Series",
            "Query": {"AccessionNumber": hashed_accession_number},
            "Expand": True,
        },
    )
    series_list = sorted(response.json(), key=series_sort_key)
    instance_ids: list[str] = []
    for series in series_list:
        modality = series.get("MainDicomTags", {}).get("Modality")
        if modality not in DICOM_MODALITIES:
            continue
        instance_ids.extend(series.get("Instances", []))
    return instance_ids


def series_sort_key(series: dict) -> tuple[int, str]:
    series_number = series.get("MainDicomTags", {}).get("SeriesNumber")
    try:
        number = int(series_number)
    except (TypeError, ValueError):
        number = 10**9
    return number, series.get("ID", "")


def download_instance(client: httpx2.Client, instance_id: str) -> FileDataset:
    response = request_with_retries(client, "GET", f"/instances/{instance_id}/file")
    return dcmread(io.BytesIO(response.content))


def write_compressed_dicom(dataset: FileDataset, destination: Path) -> None:
    compress_to_jpeg2000_lossless(dataset)
    dataset.save_as(destination, enforce_file_format=True)


def compress_to_jpeg2000_lossless(dataset: FileDataset) -> None:
    transfer_syntax = dataset.file_meta.TransferSyntaxUID
    if transfer_syntax == JPEG2000Lossless:
        return
    with COMPRESS_LOCK:
        if transfer_syntax.is_compressed:
            dataset.decompress(generate_instance_uid=False)
        dataset.compress(JPEG2000Lossless, generate_instance_uid=False)


if __name__ == "__main__":
    db = MongoClient(settings.get_mongo_uri())
    studies = get_consensus_studies(db, ANALYTICS_ROOT / "consensus_annotations.json")
    download_consensus_dicoms(studies)
