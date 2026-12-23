from pydantic import SecretStr
from pydantic_settings import BaseSettings, SettingsConfigDict


class Settings(BaseSettings):
    model_config = SettingsConfigDict(
        env_file=(".env"),
        env_file_encoding="utf-8",
        extra="ignore",
    )

    mongo_username: str
    mongo_password: SecretStr
    mongo_host: str = "mongo"
    mongo_port: int = 27017

    consensus_usernames: list[str]

    orthanc_base_url: str
    orthanc_username: str
    orthanc_password: SecretStr

    def get_mongo_uri(self) -> str:
        return f"mongodb://{self.mongo_username}:{self.mongo_password.get_secret_value()}@{self.mongo_host}:{self.mongo_port}"


settings = Settings()
