from collections import Counter
from datetime import date
from pathlib import Path

from pydicom import dcmread
from pydicom.dataset import Dataset
from tqdm import tqdm

DICOM_ROOT = Path(__file__).resolve().parent / "dataset" / "dicoms"
VIEW_POSITION_LABELS = {
    "AP": "antero-posterior",
    "PA": "postero-anterior",
    "LATERAL": "lateral",
    "LL": "left lateral",
    "RL": "right lateral",
    "LAO": "left anterior oblique",
    "RAO": "right anterior oblique",
    "LPO": "left posterior oblique",
    "RPO": "right posterior oblique",
}


def view_label(dataset: Dataset) -> str:
    code_meaning = view_code_meaning(dataset)
    if code_meaning:
        return code_meaning.replace("_", "-").lower()
    view_position = str(dataset.get("ViewPosition", "")).strip().upper()
    if view_position:
        return VIEW_POSITION_LABELS.get(view_position, view_position.lower())
    return label_from_patient_orientation(dataset)


def label_from_patient_orientation(dataset: Dataset) -> str:
    values = dataset.get("PatientOrientation")
    if not values:
        return "unknown"
    letters = {character for value in values for character in str(value).upper() if character.isalpha()}
    has_left_right = bool(letters & {"R", "L"})
    has_head_foot = bool(letters & {"H", "F"})
    has_anterior_posterior = bool(letters & {"A", "P"})
    if has_anterior_posterior and has_left_right:
        return "oblique"
    if has_anterior_posterior:
        return "lateral"
    if has_left_right and has_head_foot:
        return "frontal"
    return "unknown"


def view_code_meaning(dataset: Dataset) -> str:
    sequence = dataset.get("ViewCodeSequence")
    if not sequence:
        return ""
    return str(sequence[0].get("CodeMeaning", "")).strip()


BODY_PART_LABELS = {
    "t": "chest",
}


def examined_region(dataset: Dataset) -> str:
    body_part = str(dataset.get("BodyPartExamined", "")).strip().lower()
    if body_part:
        return BODY_PART_LABELS.get(body_part, body_part)
    sequence = dataset.get("AnatomicRegionSequence")
    if sequence:
        meaning = str(sequence[0].get("CodeMeaning", "")).strip()
        if meaning:
            return meaning.lower()
    return "unknown"


def acquisition_date(dataset: Dataset) -> date | None:
    raw = str(dataset.get("AcquisitionDate", "")).strip()
    if len(raw) < 8 or not raw[:8].isdigit():
        return None
    try:
        return date(int(raw[:4]), int(raw[4:6]), int(raw[6:8]))
    except ValueError:
        return None


def equipment_label(dataset: Dataset) -> str:
    parts = [
        str(dataset.get("Manufacturer", "")).strip(),
        str(dataset.get("ManufacturerModelName", "")).strip(),
        str(dataset.get("SoftwareVersions", "")).strip(),
    ]
    label = " ".join(part for part in parts if part)
    return label or "unknown"


def summarize_dicoms(
    dicom_root: Path,
) -> tuple[Counter[str], Counter[str], Counter[str], int, date | None, date | None, int]:
    paths = sorted(dicom_root.rglob("*.dcm")) if dicom_root.exists() else []
    views: Counter[str] = Counter()
    regions: Counter[str] = Counter()
    equipment: Counter[str] = Counter()
    failures = 0
    missing_acquisition_dates = 0
    earliest: date | None = None
    latest: date | None = None
    for path in tqdm(paths, desc="dicoms", unit="imagem"):
        try:
            dataset = dcmread(path, stop_before_pixels=True)
        except Exception:
            failures += 1
            continue
        views[view_label(dataset)] += 1
        regions[examined_region(dataset)] += 1
        equipment[equipment_label(dataset)] += 1
        acquired = acquisition_date(dataset)
        if acquired is None:
            missing_acquisition_dates += 1
            continue
        if earliest is None or acquired < earliest:
            earliest = acquired
        if latest is None or acquired > latest:
            latest = acquired
    return views, regions, equipment, failures, earliest, latest, missing_acquisition_dates


if __name__ == "__main__":
    views, regions, equipment, failures, earliest, latest, missing_acquisition_dates = summarize_dicoms(
        DICOM_ROOT
    )
    total = sum(views.values())
    print(f"images: {total}")
    if earliest is not None and latest is not None:
        print(f"acquisition dates: {earliest.isoformat()} to {latest.isoformat()}")
    else:
        print("acquisition dates: unknown")
    if missing_acquisition_dates:
        print(f"acquisition date missing: {missing_acquisition_dates}")
    print("orientations:")
    for label, count in views.most_common():
        print(f"  {label}: {count}")
    print("examined regions:")
    for label, count in regions.most_common():
        print(f"  {label}: {count}")
    print("equipment:")
    for label, count in equipment.most_common():
        print(f"  {label}: {count}")
    if failures:
        print(f"unreadable: {failures}")
