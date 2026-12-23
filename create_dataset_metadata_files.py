import csv
import json
import re
from datetime import UTC, datetime
from pathlib import Path

from pymongo import MongoClient

from schemas import DatasetMetadata, ListOfConsensusAnnotations
from settings import settings

DATASET_ROOT = Path(__file__).resolve().parent / "dataset"
ANALYTICS_ROOT = Path(__file__).resolve().parent / "analytics"
CLINICAL_INFO_OVERRIDES_PATH = Path(__file__).resolve().parent / "clinical_info_overrides.json"
DICOM_AGE = re.compile(r"(\d{3})Y")


def load_clinical_info_overrides(path: Path = CLINICAL_INFO_OVERRIDES_PATH) -> dict[str, str]:
    if not path.is_file():
        return {}
    return json.loads(path.read_text(encoding="utf-8"))


def get_dataset_metadata(
    db: MongoClient, consensus_annotations_path: str | Path
) -> list[DatasetMetadata]:
    consensus_annotations = ListOfConsensusAnnotations.validate_json(
        Path(consensus_annotations_path).read_bytes()
    )
    priority_by_accession = {
        annotation.hashed_accession_number: annotation.consensus_priority
        for annotation in consensus_annotations
    }
    hashed_accession_numbers = list(priority_by_accession)
    clinical_info_overrides = load_clinical_info_overrides()
    cursor = db["prioscan"]["studies"].find(
        {
            "hashed_accession_number": {"$in": hashed_accession_numbers},
            "stage": "dataset",
        },
        {
            "_id": 0,
            "hashed_accession_number": 1,
            "hashed_patient_id": 1,
            "age": 1,
            "age_int": 1,
            "sex": 1,
            "clinical_info": 1,
            "study_date": 1,
        },
    )

    metadata: list[DatasetMetadata] = []
    for study in cursor:
        patient_age = study_patient_age(study)
        if patient_age is None:
            continue
        accession_number = study["hashed_accession_number"]
        patient_id = study["hashed_patient_id"]
        metadata.append(
            DatasetMetadata(
                accession_number=accession_number,
                consensus_priority=priority_by_accession[accession_number],
                patient_id=patient_id,
                patient_age=patient_age,
                patient_sex=study["sex"].strip(),
                clinical_info=clinical_info_overrides.get(accession_number, study["clinical_info"]),
                acquisition_time=as_utc(study["study_date"]),
                images=dicom_images(patient_id, accession_number),
            )
        )
    metadata.sort(key=lambda item: item.accession_number)
    return metadata


def study_patient_age(study: dict) -> int | None:
    age_int = study.get("age_int")
    if isinstance(age_int, int):
        return age_int
    match = DICOM_AGE.fullmatch(study.get("age") or "")
    if match is None:
        return None
    return int(match.group(1))


def as_utc(value: datetime) -> datetime:
    if value.tzinfo is None:
        return value.replace(tzinfo=UTC)
    return value.astimezone(UTC)


def dicom_images(patient_id: str, accession_number: str) -> list[str]:
    study_dir = DATASET_ROOT / "dicoms" / patient_id / accession_number
    if not study_dir.exists():
        return []
    paths = sorted(study_dir.glob("*.dcm"), key=lambda path: int(path.stem))
    return [path.relative_to(DATASET_ROOT).as_posix() for path in paths]


def save_metadata_csv(metadata: list[DatasetMetadata], path: Path) -> None:
    fieldnames = list(DatasetMetadata.model_fields)
    rows = []
    for item in metadata:
        row = item.model_dump(mode="json")
        row["images"] = json.dumps(row["images"])
        rows.append(row)
    with path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def save_per_annotator_priorities(consensus_annotations_path: Path, output_path: Path) -> int:
    studies = json.loads(consensus_annotations_path.read_text(encoding="utf-8"))
    rows = [
        {
            "username": annotation["username"],
            "accession_number": study["hashed_accession_number"],
            "priority": annotation["priority"],
        }
        for study in studies
        for annotation in study["user_annotations"]
    ]
    rows.sort(key=lambda row: (row["username"], row["accession_number"]))
    fieldnames = ["username", "accession_number", "priority"]
    with output_path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)
    return len(rows)


if __name__ == "__main__":
    consensus_annotations_path = ANALYTICS_ROOT / "consensus_annotations.json"
    db = MongoClient(settings.get_mongo_uri())
    metadata = get_dataset_metadata(db, consensus_annotations_path)
    save_metadata_csv(metadata, DATASET_ROOT / "metadata.csv")
    annotator_rows = save_per_annotator_priorities(
        consensus_annotations_path,
        DATASET_ROOT / "per_annotator_priorities.csv",
    )
    print(len(metadata))
    print(annotator_rows)
