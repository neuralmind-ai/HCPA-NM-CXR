import csv
import json
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import LineCollection
from matplotlib.patches import Patch

DATASET_ROOT = Path(__file__).resolve().parent / "dataset"
GRAPHS_ROOT = Path(__file__).resolve().parent / "graphs"
PRIORITIES = (0, 1, 2)
PRIORITY_LABELS = {
    0: "No Findings",
    1: "Findings",
    2: "Critical Findings",
}
ANNOTATOR_PRIORITY_COLORS = {
    0: "#2ca02c",
    1: "#ffd84a",
    2: "#e53935",
}
AGE_BANDS: list[tuple[int, int | None, str]] = [
    (18, 29, "18-29"),
    (30, 39, "30-39"),
    (40, 49, "40-49"),
    (50, 59, "50-59"),
    (60, 69, "60-69"),
    (70, 79, "70-79"),
    (80, None, "80+"),
]


def load_metadata(path: Path) -> list[dict]:
    with path.open(newline="", encoding="utf-8") as file:
        rows = list(csv.DictReader(file))
    for row in rows:
        row["consensus_priority"] = int(row["consensus_priority"])
        row["patient_age"] = int(row["patient_age"])
        row["images"] = json.loads(row["images"])
    return rows


def load_reader_rows(path: Path) -> list[tuple[str, str, int]]:
    with path.open(newline="", encoding="utf-8") as file:
        return [
            (row["accession_number"], row["username"], int(row["priority"]))
            for row in csv.DictReader(file)
        ]


def reader_lists(rows: list[tuple[str, str, int]]) -> dict[str, list[int]]:
    studies: dict[str, list[int]] = defaultdict(list)
    for accession, _username, priority in rows:
        studies[accession].append(priority)
    return studies


def reader_maps(rows: list[tuple[str, str, int]]) -> dict[str, dict[str, int]]:
    studies: dict[str, dict[str, int]] = defaultdict(dict)
    for accession, username, priority in rows:
        studies[accession][username] = priority
    return studies


def divide(numerator: int, denominator: int) -> float:
    if denominator == 0:
        return 0.0
    return numerator / denominator


def cohen_kappa(observed: float, expected: float) -> float:
    if expected == 1:
        return 1.0 if observed == 1 else 0.0
    return (observed - expected) / (1 - expected)


def multiclass_cohen_kappa(pairs: list[tuple[int, int]]) -> float:
    total = len(pairs)
    if total == 0:
        return 0.0
    labels = {label for pair in pairs for label in pair}
    observed = sum(left == right for left, right in pairs) / total
    expected = 0.0
    for label in labels:
        left_rate = sum(left == label for left, _ in pairs) / total
        right_rate = sum(right == label for _, right in pairs) / total
        expected += left_rate * right_rate
    return cohen_kappa(observed, expected)


def reader_pairs(studies: dict[str, list[int]], transform) -> list[tuple[int, int]]:
    pairs: list[tuple[int, int]] = []
    for priorities in studies.values():
        labels = [transform(priority) for priority in priorities]
        for left, right in combinations(labels, 2):
            pairs.append((left, right))
            pairs.append((right, left))
    return pairs


def agreement(pairs: list[tuple[int, int]]) -> tuple[float, float]:
    matched = sum(left == right for left, right in pairs)
    return divide(matched, len(pairs)), multiclass_cohen_kappa(pairs)


def age_band(age: int) -> str:
    for start, end, label in AGE_BANDS:
        if age >= start and (end is None or age <= end):
            return label
    return str(age)


def age_summary(ages: list[int]) -> str:
    values = np.array(ages, dtype=float)
    q1, q3 = np.percentile(values, [25, 75])
    std = float(values.std(ddof=1)) if len(values) > 1 else 0.0
    return (
        f"n={len(values)}  mean={values.mean():.1f}  std={std:.1f}  "
        f"min={values.min():.0f}  q1={q1:.1f}  median={np.median(values):.1f}  "
        f"q3={q3:.1f}  max={values.max():.0f}"
    )


def print_dataset_metrics(metadata: list[dict], readers: dict[str, list[int]]) -> None:
    image_count = sum(len(row["images"]) for row in metadata)
    priorities = Counter(row["consensus_priority"] for row in metadata)
    sexes = Counter(row["patient_sex"].strip() for row in metadata)
    sizes = Counter(len(study) for study in readers.values())
    overall = reader_pairs(readers, lambda priority: priority)
    critical = reader_pairs(readers, lambda priority: int(priority == 2))
    overall_agreement, overall_kappa = agreement(overall)
    critical_agreement, critical_kappa = agreement(critical)

    print(f"studies: {len(metadata)}")
    print(f"images: {image_count}")
    print("consensus priority:")
    for priority in PRIORITIES:
        print(f"  {priority} {PRIORITY_LABELS[priority]}: {priorities[priority]}")
    print("sex:")
    for sex, count in sorted(sexes.items()):
        print(f"  {sex}: {count}")
    print(f"age (all): {age_summary([row['patient_age'] for row in metadata])}")
    for sex in sorted(sexes):
        ages = [row["patient_age"] for row in metadata if row["patient_sex"].strip() == sex]
        print(f"age ({sex}): {age_summary(ages)}")
    print("age bands:")
    for _, _, label in AGE_BANDS:
        count = sum(age_band(row["patient_age"]) == label for row in metadata)
        percent = 100 * count / len(metadata) if metadata else 0.0
        print(f"  {label}: {count} ({percent:.1f}%)")
    size_detail = ", ".join(f"{size}: {sizes[size]}" for size in sorted(sizes))
    print("reader agreement")
    print(f"studies: {len(readers)} ({size_detail})")
    print(f"pairwise agreement: {overall_agreement:.3f}")
    print(f"cohen kappa: {overall_kappa:.3f}")
    print(f"critical findings pairwise agreement: {critical_agreement:.3f}")
    print(f"critical findings cohen kappa: {critical_kappa:.3f}")


def percent_agreement(left: dict[str, int], right: dict[str, int]) -> float:
    shared = set(left) & set(right)
    matches = sum(left[accession] == right[accession] for accession in shared)
    return 100 * divide(matches, len(shared))


def agreement_text_color(value: float, minimum: float) -> str:
    normalized = (value - minimum) / (100 - minimum)
    red, green, blue, _ = plt.get_cmap("viridis")(normalized)
    luminance = 0.2126 * red + 0.7152 * green + 0.0722 * blue
    if luminance > 0.62:
        return "#1a1a1a"
    return "white"


def save_interrater_agreement_chart(
    readers: dict[str, dict[str, int]], consensus: dict[str, int], path: Path
) -> None:
    ratings: dict[str, dict[str, int]] = {"Consensus": consensus}
    for accession, study_readers in readers.items():
        for username, priority in study_readers.items():
            ratings.setdefault(username, {})[accession] = priority
    labels = [*sorted(username for username in ratings if username != "Consensus"), "Consensus"]
    matrix = np.full((len(labels), len(labels)), np.nan)
    for row, row_label in enumerate(labels):
        for column in range(row + 1):
            if row == column:
                matrix[row, column] = 100.0
            else:
                matrix[row, column] = percent_agreement(ratings[row_label], ratings[labels[column]])
    minimum = float(np.floor(np.nanmin(matrix[np.tril_indices(len(labels), k=-1)]) / 5) * 5)

    figure, axis = plt.subplots(figsize=(11.2, 8.6))
    colormap = plt.get_cmap("viridis").copy()
    colormap.set_bad("white")
    image = axis.imshow(matrix, cmap=colormap, vmin=minimum, vmax=100, aspect="equal")
    for row in range(len(labels)):
        for column in range(row + 1):
            axis.text(
                column,
                row,
                f"{matrix[row, column]:.1f}%",
                ha="center",
                va="center",
                fontsize=12,
                color=agreement_text_color(matrix[row, column], minimum),
            )
    axis.set_title("Agreement Heatmap", loc="left", fontsize=18, pad=14)
    axis.set_xticks(range(len(labels)), labels, rotation=40, ha="right", fontsize=13)
    axis.set_yticks(range(len(labels)), labels, fontsize=13)
    axis.tick_params(length=0)
    axis.set_xticks(np.arange(-0.5, len(labels), 1), minor=True)
    axis.set_yticks(np.arange(-0.5, len(labels), 1), minor=True)
    axis.grid(which="minor", color="white", linestyle="-", linewidth=3)
    axis.tick_params(which="minor", length=0)
    for spine in axis.spines.values():
        spine.set_visible(False)
    colorbar = figure.colorbar(image, ax=axis, pad=0.02, fraction=0.046)
    ticks = np.arange(minimum, 101, 5)
    colorbar.set_ticks(ticks)
    colorbar.set_ticklabels([f"{tick:.0f}%" for tick in ticks])
    colorbar.set_label("Agreement (%)", fontsize=14)
    colorbar.ax.tick_params(labelsize=13, length=0)
    colorbar.outline.set_visible(False)
    figure.tight_layout()
    figure.savefig(path, format="svg", bbox_inches="tight")
    plt.close(figure)


def largest_annotator_trios(
    readers: dict[str, dict[str, int]], count: int = 2
) -> list[tuple[tuple[str, str, str], list[str]]]:
    studies_by_trio: dict[tuple[str, str, str], list[str]] = {}
    for accession, study_readers in readers.items():
        usernames = tuple(sorted(study_readers))
        if len(usernames) != 3:
            continue
        studies_by_trio.setdefault(usernames, []).append(accession)
    ranked = sorted(studies_by_trio.items(), key=lambda item: (-len(item[1]), item[0]))
    return ranked[:count]


def kappa_text_color(value: float) -> str:
    red, green, blue, _ = plt.get_cmap("viridis")((value + 1) / 2)
    luminance = 0.2126 * red + 0.7152 * green + 0.0722 * blue
    if luminance > 0.62:
        return "#1a1a1a"
    return "white"


def save_cohen_kappa_chart(readers: dict[str, dict[str, int]], path: Path) -> None:
    ratings: dict[str, dict[str, int]] = defaultdict(dict)
    for accession, study_readers in readers.items():
        for username, priority in study_readers.items():
            ratings[username][accession] = priority
    trios = largest_annotator_trios(readers)
    figure, axes = plt.subplots(1, 2, figsize=(13.5, 6.2))
    colormap = plt.get_cmap("viridis").copy()
    colormap.set_bad("white")
    image = None
    for axis, (labels, accessions) in zip(axes.ravel(), trios):
        matrix = np.full((3, 3), np.nan)
        for row, left in enumerate(labels):
            for column in range(row + 1):
                if row == column:
                    matrix[row, column] = 1.0
                    continue
                right = labels[column]
                pairs = [(ratings[left][accession], ratings[right][accession]) for accession in accessions]
                matrix[row, column] = multiclass_cohen_kappa(pairs)
        image = axis.imshow(matrix, cmap=colormap, vmin=-1, vmax=1, aspect="equal")
        for row in range(3):
            for column in range(row + 1):
                axis.text(
                    column,
                    row,
                    f"{matrix[row, column]:.3f}",
                    ha="center",
                    va="center",
                    fontsize=14,
                    color=kappa_text_color(matrix[row, column]),
                )
        axis.set_title(f"n = {len(accessions)}", fontsize=16, pad=10)
        axis.set_xticks(range(3), labels, rotation=35, ha="right", fontsize=13)
        axis.set_yticks(range(3), labels, fontsize=13)
        axis.tick_params(length=0)
        axis.set_xticks(np.arange(-0.5, 3, 1), minor=True)
        axis.set_yticks(np.arange(-0.5, 3, 1), minor=True)
        axis.grid(which="minor", color="white", linestyle="-", linewidth=4)
        axis.tick_params(which="minor", length=0)
        for spine in axis.spines.values():
            spine.set_visible(False)
    figure.suptitle("Cohen's κ", fontsize=18, ha="center", x=0.46, y=0.98)
    figure.subplots_adjust(left=0.08, right=0.86, bottom=0.16, top=0.84, wspace=0.45)
    colorbar = figure.colorbar(image, cax=figure.add_axes((0.89, 0.24, 0.018, 0.52)))
    colorbar.set_ticks([-1, -0.5, 0, 0.5, 1])
    colorbar.set_ticklabels(["-1.00", "-0.50", "0.00", "0.50", "1.00"])
    colorbar.set_label("Cohen's κ", fontsize=15)
    colorbar.ax.tick_params(labelsize=13, length=0)
    colorbar.outline.set_visible(False)
    figure.savefig(path, format="svg", bbox_inches="tight")
    plt.close(figure)


def save_annotator_agreement_chart(readers: dict[str, dict[str, int]], path: Path) -> None:
    studies = sorted(readers.values(), key=lambda study: tuple(sorted(study.values())))
    row_count = max(len(study) for study in studies)
    segments = []
    colors = []
    for study_index, study in enumerate(studies):
        for row_index, priority in enumerate(sorted(study.values())):
            x = study_index + 0.5
            segments.append([(x, row_index), (x, row_index + 1)])
            colors.append(ANNOTATOR_PRIORITY_COLORS[priority])

    figure, axis = plt.subplots(figsize=(14, 3.2))
    axis.add_collection(LineCollection(segments, colors=colors, linewidths=1, capstyle="butt"))
    axis.set_xlim(0, len(studies))
    axis.set_ylim(0, row_count)
    axis.set_xlabel("Study", fontsize=13)
    axis.set_ylabel("Annotation", fontsize=13)
    axis.set_yticks([index + 0.5 for index in range(row_count)])
    axis.set_yticklabels([str(index + 1) for index in range(row_count)])
    axis.set_xticks(range(50, len(studies) + 1, 50))
    axis.tick_params(axis="both", labelsize=12)
    axis.tick_params(axis="y", length=0)
    for spine in axis.spines.values():
        spine.set_visible(False)
    axis.legend(
        handles=[
            Patch(facecolor=ANNOTATOR_PRIORITY_COLORS[priority], edgecolor="none", label=PRIORITY_LABELS[priority])
            for priority in PRIORITIES
        ],
        frameon=False,
        loc="upper center",
        ncol=len(PRIORITIES),
        fontsize=14,
        bbox_to_anchor=(0.5, 1.22),
    )
    figure.tight_layout()
    figure.savefig(path, format="svg", bbox_inches="tight")
    plt.close(figure)


def main() -> None:
    metadata = load_metadata(DATASET_ROOT / "metadata.csv")
    reader_rows = load_reader_rows(DATASET_ROOT / "per_annotator_priorities.csv")
    readers = reader_lists(reader_rows)
    reader_by_username = reader_maps(reader_rows)
    consensus = {row["accession_number"]: row["consensus_priority"] for row in metadata}
    print_dataset_metrics(metadata, readers)
    GRAPHS_ROOT.mkdir(parents=True, exist_ok=True)
    save_interrater_agreement_chart(reader_by_username, consensus, GRAPHS_ROOT / "interrater_agreement.svg")
    save_cohen_kappa_chart(reader_by_username, GRAPHS_ROOT / "cohen_kappa.svg")
    save_annotator_agreement_chart(reader_by_username, GRAPHS_ROOT / "annotator_agreement.svg")
    for path in sorted(GRAPHS_ROOT.glob("*.svg")):
        print(path)


if __name__ == "__main__":
    main()
