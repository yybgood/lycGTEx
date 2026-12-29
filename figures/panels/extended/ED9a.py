"""Render the ED9a intermediate image before importing it into R."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

INPUT_FILE = "data/figures/ED9/mashR_direction.txt"

OUTPUT_PNG = "fig/panels/ExtendedDataFig9a_3D.png"

FONT_FAMILY = "Arial"

FS_AXIS_TITLE = 7
FS_AXIS_TEXT = 6
FS_LEGEND = 6
FS_ANNOT = 6

COLORS = {
    "Same direction": "#1f77b4",
    "Different direction": "#ff7f0e",
}

CUSTOM_ORDER = [
    "gill",
    "skin",
    "brain",
    "intestine",
    "splenic",
    "kidney",
    "liver",
    "muscle",
]

DISPLAY_LABELS = {
    "gill": "Gill",
    "skin": "Skin",
    "brain": "Brain",
    "intestine": "Intestine",
    "splenic": "Spleen",
    "kidney": "Kidney",
    "liver": "Liver",
    "muscle": "Muscle",
}

plt.rcParams["font.family"] = FONT_FAMILY
plt.rcParams["font.size"] = FS_AXIS_TEXT

df = pd.read_csv(
    INPUT_FILE,
    sep="\t"
)

required = {
    "org1",
    "org2",
    "Same direction",
    "Different direction",
}

missing = required.difference(df.columns)

if missing:
    raise ValueError(
        "Missing required column(s): "
        + ", ".join(sorted(missing))
    )

df_swap = df.copy()

df_swap = df_swap.rename(
    columns={
        "org1": "org2",
        "org2": "org1",
    }
)

df_full = pd.concat(
    [df, df_swap],
    ignore_index=True
)

x_labels = CUSTOM_ORDER
y_labels = CUSTOM_ORDER

x_map = {
    org: i
    for i, org in enumerate(x_labels)
}

y_map = {
    org: i
    for i, org in enumerate(y_labels)
}

num_x = len(x_labels)
num_y = len(y_labels)

data_cube = np.zeros(
    (
        num_x,
        num_y,
        2,
    )
)

for _, row in df_full.iterrows():

    if (
        row["org1"] not in x_map
        or row["org2"] not in y_map
    ):
        continue

    i = x_map[
        row["org1"]
    ]

    j = y_map[
        row["org2"]
    ]

    data_cube[
        i,
        j,
        0
    ] = row[
        "Same direction"
    ]

    data_cube[
        i,
        j,
        1
    ] = row[
        "Different direction"
    ]

fig = plt.figure(
    figsize=(4.6, 4.0)
)

fig.patch.set_alpha(0)

ax = fig.add_subplot(
    111,
    projection="3d"
)

ax.set_facecolor(
    (1, 1, 1, 0)
)

dx = 0.30
dy = 0.30

for i, org1 in enumerate(
    x_labels
):

    for j, org2 in enumerate(
        y_labels
    ):

        if i >= j:
            continue

        same = data_cube[
            i,
            j,
            0
        ]

        diff = data_cube[
            i,
            j,
            1
        ]

        total = same + diff

        bottom = 0

        for value, category in [
            (
                same,
                "Same direction",
            ),
            (
                diff,
                "Different direction",
            ),
        ]:

            if value <= 0:
                continue

            ax.bar3d(
                i,
                j,
                bottom,
                dx,
                dy,
                value,
                color=COLORS[
                    category
                ],
                alpha=0.88,
                edgecolor="black",
                linewidth=0.18,
                shade=True,
            )

            bottom += value

        if total > 0:

            diff_pct = (
                diff
                / total
                * 100
            )

            ax.text(
                i + dx / 2,
                j + dy / 2,
                total * 1.07,
                f"{diff_pct:.0f}%",
                color="black",
                ha="center",
                va="bottom",
                fontsize=FS_ANNOT,
                fontweight="normal",
                clip_on=False,
            )

tick_pos = (
    np.arange(
        len(CUSTOM_ORDER)
    )
    + dx / 2
)

ax.set_xticks(
    tick_pos
)

ax.set_yticks(
    tick_pos
)

ax.set_xticklabels(
    [
        DISPLAY_LABELS[x]
        for x in x_labels
    ],
    fontsize=FS_AXIS_TEXT,
    fontweight="normal",
    rotation=42,
    ha="right",
)

ax.set_yticklabels(
    [
        DISPLAY_LABELS[x]
        for x in y_labels
    ],
    fontsize=FS_AXIS_TEXT,
    fontweight="normal",
    rotation=10,
    ha="right",
)

ax.tick_params(
    axis="x",
    pad=1,
    labelsize=FS_AXIS_TEXT,
    width=0.35,
)

ax.tick_params(
    axis="y",
    pad=1,
    labelsize=FS_AXIS_TEXT,
    width=0.35,
)

ax.tick_params(
    axis="z",
    pad=1,
    labelsize=FS_AXIS_TEXT,
    width=0.35,
)

ax.set_xlabel(
    "",
    labelpad=8,
    fontsize=FS_AXIS_TITLE,
    fontweight="normal",
)

ax.set_ylabel(
    "",
    labelpad=8,
    fontsize=FS_AXIS_TITLE,
    fontweight="normal",
)

ax.set_zlabel(
    "Count",
    labelpad=3,
    fontsize=FS_AXIS_TITLE,
    fontweight="normal",
)

ax.view_init(
    elev=25,
    azim=130
)

legend_handles = [
    Patch(
        facecolor=COLORS[
            "Same direction"
        ],
        edgecolor="none",
        label="Concordant",
    ),
    Patch(
        facecolor=COLORS[
            "Different direction"
        ],
        edgecolor="none",
        label="Discordant",
    ),
]

ax.legend(
    handles=legend_handles,
    loc="upper left",
    frameon=False,
    fontsize=FS_LEGEND,
    borderaxespad=0.1,
    handlelength=1.0,
    handletextpad=0.4,
)

plt.subplots_adjust(
    left=0.01,
    right=0.95,
    bottom=0.03,
    top=0.99,
)

Path(OUTPUT_PNG).parent.mkdir(parents=True, exist_ok=True)
plt.savefig(
    OUTPUT_PNG,
    dpi=600,
    transparent=True,
    bbox_inches="tight",
    pad_inches=0.02,
)

plt.close(fig)
