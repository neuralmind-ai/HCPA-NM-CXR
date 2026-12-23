import json
from collections import Counter
from pathlib import Path

from pymongo import MongoClient

from settings import settings
from schemas import ConsensusAnnotation, ListOfConsensusAnnotations, Priority, UserAnnotationWithConsensus

ROOT = Path(__file__).resolve().parent
PII_ACCESSIONS_PATH = ROOT / "pii_in_images.json"


def load_pii_accession_numbers(path: Path = PII_ACCESSIONS_PATH) -> set[str]:
    return set(json.loads(path.read_text(encoding="utf-8")))


def group_user_annotations(
    db: MongoClient,
    usernames: list[str],
    excluded_accession_numbers: set[str] | None = None,
) -> dict[str, list[UserAnnotationWithConsensus]]:
    excluded_accession_numbers = excluded_accession_numbers or set()
    cursor = db["prioscan"]["hcpa_annotations"].find(
        {"username": {"$in": usernames}},
        {"_id": 0, "username": 1, "hashed_accession_number": 1, "priority": 1},
    )

    annotations_by_accession: dict[str, list[UserAnnotationWithConsensus]] = {}
    for annotation in cursor:
        try:
            priority = Priority(annotation["priority"])
        except ValueError:
            continue
        hashed_accession_number = annotation["hashed_accession_number"]
        if hashed_accession_number in excluded_accession_numbers:
            continue
        annotations_by_accession.setdefault(hashed_accession_number, []).append(
            UserAnnotationWithConsensus(
                username=annotation["username"],
                priority=priority,
            )
        )
    return annotations_by_accession


def get_consensus_annotations(
    db: MongoClient,
    usernames: list[str],
    excluded_accession_numbers: set[str] | None = None,
) -> ListOfConsensusAnnotations:
    annotations_by_accession = group_user_annotations(db, usernames, excluded_accession_numbers)

    consensus_annotations: list[ConsensusAnnotation] = []
    for hashed_accession_number, user_annotations in annotations_by_accession.items():
        if len(user_annotations) < 3:
            continue
        consensus_priority, count = Counter(
            annotation.priority for annotation in user_annotations
        ).most_common(1)[0]
        if count * 2 <= len(user_annotations):
            continue
        consensus_annotations.append(
            ConsensusAnnotation(
                hashed_accession_number=hashed_accession_number,
                consensus_priority=consensus_priority,
                user_annotations=user_annotations,
            )
        )
    return consensus_annotations


if __name__ == "__main__":
    db = MongoClient(settings.get_mongo_uri())
    user_annotations: ListOfConsensusAnnotations = get_consensus_annotations(
        db,
        settings.consensus_usernames,
        load_pii_accession_numbers(),
    )
    output_path = Path(__file__).resolve().parent / "analytics" / "consensus_annotations.json"
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_bytes(ListOfConsensusAnnotations.dump_json(user_annotations, indent=2))