import hashlib
from datetime import datetime

from pydantic import AwareDatetime, BaseModel, TypeAdapter, field_validator
from enum import Enum


def hash_acc(accession_number: str, limit=16) -> str:
    hashed = hashlib.sha256(accession_number.encode()).hexdigest()[:limit]
    return hashed


class Priority(Enum):
    NO_FINDINGS = 0
    FINDINGS = 1
    ALARMING_FINDINGS = 2


class UserAnnotation(BaseModel):
    username: str
    hashed_accession_number: str
    priority: Priority


class UserAnnotationWithConsensus(BaseModel):
    username: str
    priority: Priority

    @field_validator("username", mode="before")
    @classmethod
    def hash_username(cls, username: str) -> str:
        return hash_acc(username, limit=12)


class ConsensusAnnotation(BaseModel):
    hashed_accession_number: str
    consensus_priority: Priority
    user_annotations: list[UserAnnotationWithConsensus]


ListOfConsensusAnnotations = TypeAdapter(list[ConsensusAnnotation])


class StudyAnnotations(BaseModel):
    hashed_accession_number: str
    user_annotations: list[UserAnnotationWithConsensus]


ListOfStudyAnnotations = TypeAdapter(list[StudyAnnotations])


class ConsensusStudy(BaseModel):
    hashed_accession_number: str
    hashed_patient_id: str


ListOfConsensusStudies = TypeAdapter(list[ConsensusStudy])


class DatasetMetadata(BaseModel):
    accession_number: str
    consensus_priority: Priority
    patient_id: str
    patient_age: int
    patient_sex: str
    clinical_info: str
    acquisition_time: AwareDatetime
    images: list[str]


ListOfDatasetMetadata = TypeAdapter(list[DatasetMetadata])


class StudyPriorization(BaseModel):
    accession_number: str
    hashed_accession_number: str
    clinical_info: str
    medical_report: str
    timestamp_medical_report: datetime
    model: str
    priority: int
    justification: str
    findings: str