"""Generates the end-to-end architecture and workflow diagram for README.md."""

from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import NamedTuple

from PIL import Image, ImageDraw, ImageFont

REPO_ROOT = Path(__file__).resolve().parent.parent

_REGULAR_FONTS = (
    "/usr/share/fonts/truetype/roboto/unhinted/RobotoTTF/Roboto-Regular.ttf",
    "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
    "/usr/share/fonts/truetype/liberation/LiberationSans-Regular.ttf",
    "/System/Library/Fonts/Supplemental/Arial.ttf",
    "C:/Windows/Fonts/segoeui.ttf",
    "C:/Windows/Fonts/arial.ttf",
)
_BOLD_FONTS = (
    "/usr/share/fonts/truetype/roboto/unhinted/RobotoTTF/Roboto-Bold.ttf",
    "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf",
    "/usr/share/fonts/truetype/liberation/LiberationSans-Bold.ttf",
    "/System/Library/Fonts/Supplemental/Arial Bold.ttf",
    "C:/Windows/Fonts/segoeuib.ttf",
    "C:/Windows/Fonts/arialbd.ttf",
)
_MONO_FONTS = (
    "/usr/share/fonts/truetype/dejavu/DejaVuSansMono.ttf",
    "/usr/share/fonts/truetype/liberation/LiberationMono-Regular.ttf",
    "/System/Library/Fonts/Menlo.ttc",
    "C:/Windows/Fonts/consola.ttf",
)

_WHITE = (255, 255, 255)
_SLATE_900 = (15, 23, 42)
_SLATE_800 = (30, 41, 59)
_SLATE_700 = (51, 65, 85)
_SLATE_600 = (71, 85, 105)
_SLATE_500 = (100, 116, 139)
_SLATE_400 = (148, 163, 184)
_SLATE_300 = (203, 213, 225)
_SLATE_200 = (226, 232, 240)
_SLATE_100 = (241, 245, 249)
_SLATE_50 = (248, 250, 252)
_SKY_600 = (2, 132, 199)
_RED_600 = (220, 38, 38)
_RED_50 = (254, 242, 242)
_RED_200 = (254, 202, 202)
_CHROME_DOTS = ((239, 68, 68), (245, 158, 11), (16, 185, 129))


class _MetricCard(NamedTuple):
    label: str
    value: str
    is_alert: bool


@dataclass(frozen=True)
class _Fonts:
    tag: ImageFont.ImageFont
    title: ImageFont.ImageFont
    subtitle: ImageFont.ImageFont
    col_hdr: ImageFont.ImageFont
    badge: ImageFont.ImageFont
    card_title: ImageFont.ImageFont
    card_desc: ImageFont.ImageFont
    mono: ImageFont.ImageFont
    stage_hdr: ImageFont.ImageFont
    stage_title: ImageFont.ImageFont
    mod_name: ImageFont.ImageFont
    mod_sub: ImageFont.ImageFont


def _resolve_font(candidates: Sequence[str], size: int) -> tuple[str | None, ImageFont.ImageFont]:
    """Load the first usable TrueType font at `size`, returning (path, font)."""
    for candidate in candidates:
        try:
            return candidate, ImageFont.truetype(candidate, size)
        except OSError:
            continue
    return None, ImageFont.load_default()


def _load_font(candidates: Sequence[str], size: int) -> ImageFont.ImageFont:
    """Resolve the first available TrueType font across OSes, falling back cleanly."""
    _, font = _resolve_font(candidates, size)
    return font


def _load_font_family(
    font_path: str | None, size: int, fallback_candidates: Sequence[str] = ()
) -> ImageFont.ImageFont:
    if font_path is not None:
        try:
            return ImageFont.truetype(font_path, size)
        except OSError:
            remaining = [c for c in fallback_candidates if c != font_path]
            if remaining:
                return _load_font(remaining, size)
    return ImageFont.load_default()


def _load_diagram_fonts() -> _Fonts:
    bold_path, f_bold_15 = _resolve_font(_BOLD_FONTS, 15)
    regular_path, f_regular_15 = _resolve_font(_REGULAR_FONTS, 15)
    _, f_mono_14 = _resolve_font(_MONO_FONTS, 14)

    return _Fonts(
        tag=f_bold_15,
        title=_load_font_family(bold_path, 36, _BOLD_FONTS),
        subtitle=_load_font_family(regular_path, 19, _REGULAR_FONTS),
        col_hdr=_load_font_family(bold_path, 16, _BOLD_FONTS),
        badge=_load_font_family(bold_path, 13, _BOLD_FONTS),
        card_title=_load_font_family(bold_path, 19, _BOLD_FONTS),
        card_desc=f_regular_15,
        mono=f_mono_14,
        stage_hdr=_load_font_family(bold_path, 14, _BOLD_FONTS),
        stage_title=_load_font_family(bold_path, 20, _BOLD_FONTS),
        mod_name=f_bold_15,
        mod_sub=_load_font_family(regular_path, 13, _REGULAR_FONTS),
    )


def _draw_col_header(
    draw: ImageDraw.ImageDraw, fonts: _Fonts, x: int, top_y: int, w: int, title: str, badge_text: str
) -> None:
    draw.text((x, top_y), title, font=fonts.col_hdr, fill=_SLATE_700)
    bw = draw.textlength(badge_text, font=fonts.badge) + 20
    bx = x + w - bw
    draw.rounded_rectangle([bx, top_y - 3, bx + bw, top_y + 21], radius=4, fill=_SLATE_100)
    draw.text((bx + bw / 2, top_y + 9), badge_text, font=fonts.badge, fill=_SLATE_600, anchor="mm")
    draw.line([(x, top_y + 30), (x + w, top_y + 30)], fill=_SLATE_200, width=2)


def _draw_kv_box(
    draw: ImageDraw.ImageDraw,
    fonts: _Fonts,
    x: int,
    top_y: int,
    w: int,
    height: int,
    lines: Sequence[tuple[str, str]],
) -> None:
    draw.rounded_rectangle(
        [x + 24, top_y, x + w - 24, top_y + height],
        radius=6,
        fill=_SLATE_50,
        outline=_SLATE_200,
        width=1,
    )
    for idx, (key, val) in enumerate(lines):
        ly = top_y + 16 + idx * 26
        draw.text((x + 38, ly), key, font=fonts.mono, fill=_SKY_600)
        kw = draw.textlength(key, font=fonts.mono)
        draw.text((x + 38 + kw, ly), val, font=fonts.mono, fill=_SLATE_900)


def _draw_right_arrow(draw: ImageDraw.ImageDraw, x: int, w: int, mid_y: int) -> None:
    start_x = x + 12
    end_x = x + w - 12
    draw.line([(start_x, mid_y), (end_x, mid_y)], fill=_SLATE_500, width=3)
    draw.polygon(
        [(end_x, mid_y), (end_x - 10, mid_y - 7), (end_x - 10, mid_y + 7)],
        fill=_SLATE_500,
    )


def _draw_stage_card(
    draw: ImageDraw.ImageDraw,
    fonts: _Fonts,
    col_x: int,
    col_w: int,
    top_y: int,
    height: int,
    stage_label: str,
    stage_title: str,
    modules: Sequence[tuple[str, str]],
    *,
    mod_height: int,
    mod_step: int,
    title_y_offset: int,
    sub_y_offset: int,
) -> None:
    draw.rounded_rectangle(
        [col_x + 22, top_y, col_x + col_w - 22, top_y + height],
        radius=8,
        fill=_WHITE,
        outline=_SLATE_300,
        width=1,
    )
    draw.text((col_x + 42, top_y + 20), stage_label, font=fonts.stage_hdr, fill=_SKY_600)
    draw.text((col_x + 42, top_y + 42), stage_title, font=fonts.stage_title, fill=_SLATE_900)

    mod_top = top_y + 82
    for idx, (m_title, m_sub) in enumerate(modules):
        my = mod_top + idx * mod_step
        draw.rounded_rectangle(
            [col_x + 42, my, col_x + col_w - 42, my + mod_height],
            radius=6,
            fill=_SLATE_50,
            outline=_SLATE_200,
            width=1,
        )
        draw.rounded_rectangle([col_x + 42, my, col_x + 48, my + mod_height], radius=2, fill=_SKY_600)
        draw.text((col_x + 62, my + title_y_offset), m_title, font=fonts.mod_name, fill=_SLATE_900)
        draw.text((col_x + 62, my + sub_y_offset), m_sub, font=fonts.mod_sub, fill=_SLATE_600)


def _draw_header(draw: ImageDraw.ImageDraw, fonts: _Fonts, width: int) -> None:
    draw.text((width // 2, 42), "COMPUTATIONAL GENOMICS ARCHITECTURE", font=fonts.tag, fill=_SKY_600, anchor="mm")
    draw.text(
        (width // 2, 82),
        "AlphaGenome Variant Visualization and Interpretation Skill",
        font=fonts.title,
        fill=_SLATE_900,
        anchor="mm",
    )
    draw.text(
        (width // 2, 120),
        "Automated functional regulatory analysis across 11 molecular modalities and interactive multi-track WebGL dashboard compilation",
        font=fonts.subtitle,
        fill=_SLATE_600,
        anchor="mm",
    )


def _draw_nl_query_card(
    draw: ImageDraw.ImageDraw, fonts: _Fonts, col_x: int, col_w: int, top_y: int, height: int
) -> None:
    draw.rounded_rectangle(
        [col_x, top_y, col_x + col_w, top_y + height],
        radius=8,
        fill=_WHITE,
        outline=_SLATE_300,
        width=1,
    )
    draw.text((col_x + 24, top_y + 24), "Option A: Natural Language Query", font=fonts.card_title, fill=_SLATE_900)
    desc_a = (
        "Conversational prompt specifying genomic\n"
        "coordinate, allele substitution, target gene,\n"
        "and tissue context."
    )
    draw.multiline_text((col_x + 24, top_y + 56), desc_a, font=fonts.card_desc, fill=_SLATE_600, spacing=6)

    kv_box_top = top_y + 132
    _draw_kv_box(
        draw,
        fonts,
        col_x,
        kv_box_top,
        col_w,
        130,
        (
            ("Variant: ", "chr21:46126238 G>C"),
            ("Gene:    ", "COL6A2 (Ensembl GTF)"),
            ("Tissue:  ", "Skeletal Muscle"),
            ("Action:  ", "Quantify & Visualize"),
        ),
    )

    prompt_box_top = kv_box_top + 148
    draw.rounded_rectangle(
        [col_x + 24, prompt_box_top, col_x + col_w - 24, top_y + height - 24],
        radius=6,
        fill=_WHITE,
        outline=_SLATE_200,
        width=1,
    )
    draw.text((col_x + 36, prompt_box_top + 14), "Sample Prompt:", font=fonts.badge, fill=_SLATE_500)
    sample_prompt = (
        '"Analyze chr21:46126238 G>C in COL6A2\n'
        "in skeletal muscle. Quantify splicing impact,\n"
        'exon skipping, and generate the dashboard."'
    )
    draw.multiline_text(
        (col_x + 36, prompt_box_top + 36), sample_prompt, font=fonts.card_desc, fill=_SLATE_700, spacing=5
    )


def _draw_pipeline_file_card(
    draw: ImageDraw.ImageDraw, fonts: _Fonts, col_x: int, col_w: int, top_y: int, bot_y: int
) -> None:
    draw.rounded_rectangle(
        [col_x, top_y, col_x + col_w, bot_y],
        radius=8,
        fill=_WHITE,
        outline=_SLATE_300,
        width=1,
    )
    draw.text((col_x + 24, top_y + 24), "Option B: Structured Pipeline File", font=fonts.card_title, fill=_SLATE_900)
    desc_b = (
        "Direct attachment of pre-computed variant\n"
        "payloads or sequencing splice read counts."
    )
    draw.multiline_text((col_x + 24, top_y + 56), desc_b, font=fonts.card_desc, fill=_SLATE_600, spacing=6)

    _draw_kv_box(
        draw,
        fonts,
        col_x,
        top_y + 118,
        col_w,
        105,
        (
            ("File:    ", "sample_variant_upload.json"),
            ("Formats: ", ".json"),
            ("Schema:  ", "11 Epigenomic Modalities"),
        ),
    )


def _draw_inputs_column(
    draw: ImageDraw.ImageDraw, fonts: _Fonts, col_x: int, col_w: int, top_y: int, bot_y: int
) -> None:
    _draw_col_header(draw, fonts, col_x, top_y, col_w, "1. DATA INPUTS", "INPUT")
    nl_card_top = top_y + 48
    nl_card_h = 460
    _draw_nl_query_card(draw, fonts, col_x, col_w, nl_card_top, nl_card_h)
    file_card_top = nl_card_top + nl_card_h + 24
    _draw_pipeline_file_card(draw, fonts, col_x, col_w, file_card_top, bot_y)


def _draw_workflow_column(
    draw: ImageDraw.ImageDraw, fonts: _Fonts, col_x: int, col_w: int, top_y: int, bot_y: int
) -> None:
    _draw_col_header(draw, fonts, col_x, top_y, col_w, "2. CORE ANALYTICAL WORKFLOW", "PROCESSING")

    eng_top = top_y + 48
    draw.rounded_rectangle(
        [col_x, eng_top, col_x + col_w, bot_y],
        radius=10,
        fill=_SLATE_50,
        outline=_SLATE_300,
        width=2,
    )

    s1_top = eng_top + 24
    s1_h = 560
    _draw_stage_card(
        draw,
        fonts,
        col_x,
        col_w,
        s1_top,
        s1_h,
        "STAGE 1",
        "Quantitative Biological Processing",
        (
            ("Gene & Transcript Resolution", "Maps coordinates to Ensembl exons, strand, and TSS intervals"),
            ("Biosample Ontology Resolver", "Standardizes tissue terms to UBERON, CL, and EFO CURIEs"),
            ("Splicing & Delta PSI Engine", "Evaluates canonical splice donor/acceptor loss and NMD risk"),
            ("In-Silico Mutagenesis & Motif Scanner", "Computes 40bp perturbation matrices and JASPAR PWM shifts"),
        ),
        mod_height=94,
        mod_step=112,
        title_y_offset=20,
        sub_y_offset=48,
    )

    conn_x = col_x + col_w // 2
    conn_y = s1_top + s1_h + 28
    draw.text((conn_x, conn_y), "Structured JSON Intermediate", font=fonts.badge, fill=_SLATE_600, anchor="mm")
    draw.line([(conn_x, s1_top + s1_h + 6), (conn_x, conn_y - 12)], fill=_SLATE_500, width=2)
    draw.line([(conn_x, conn_y + 12), (conn_x, conn_y + 28)], fill=_SLATE_500, width=2)
    draw.polygon([(conn_x, conn_y + 32), (conn_x - 6, conn_y + 22), (conn_x + 6, conn_y + 22)], fill=_SLATE_500)

    s2_top = conn_y + 38
    s2_h = bot_y - 24 - s2_top
    _draw_stage_card(
        draw,
        fonts,
        col_x,
        col_w,
        s2_top,
        s2_h,
        "STAGE 2",
        "Interactive UI Dashboard Compilation",
        (
            ("Causal Mechanism Synthesis", "Constructs 5-stage biological cascade from DNA to phenotype"),
            ("Standalone WebGL & HTML5 Bundler", "Compiles zero-dependency interactive visual artifact"),
        ),
        mod_height=90,
        mod_step=108,
        title_y_offset=18,
        sub_y_offset=46,
    )


def _draw_executive_summary_card(
    draw: ImageDraw.ImageDraw, fonts: _Fonts, col_x: int, col_w: int, top_y: int, height: int
) -> None:
    draw.rounded_rectangle(
        [col_x, top_y, col_x + col_w, top_y + height],
        radius=8,
        fill=_WHITE,
        outline=_SLATE_300,
        width=1,
    )
    draw.text(
        (col_x + 24, top_y + 22),
        "Executive Biological Summary (Chat Response)",
        font=fonts.card_title,
        fill=_SLATE_900,
    )

    badge_text = "HIGH REGULATORY SEVERITY (94%)"
    badge_w = draw.textlength(badge_text, font=fonts.badge) + 20
    draw.rounded_rectangle(
        [col_x + col_w - 24 - badge_w, top_y + 18, col_x + col_w - 24, top_y + 44],
        radius=4,
        fill=_RED_50,
        outline=_RED_200,
        width=1,
    )
    draw.text((col_x + col_w - 24 - badge_w / 2, top_y + 31), badge_text, font=fonts.badge, fill=_RED_600, anchor="mm")

    metrics = (
        _MetricCard("PRIMARY MECHANISM", "Splice Donor Loss", is_alert=True),
        _MetricCard("SPLICING SHIFT", "Delta PSI = -0.960", is_alert=True),
        _MetricCard("TRANSCRIPT IMPACT", "Exon 3 Skipping", is_alert=False),
        _MetricCard("EXPRESSION CONSEQUENCE", "-65% via NMD", is_alert=True),
    )
    grid_top = top_y + 64
    box_w = (col_w - 48 - 36) // 4
    for idx, metric in enumerate(metrics):
        bx = col_x + 24 + idx * (box_w + 12)
        draw.rounded_rectangle(
            [bx, grid_top, bx + box_w, grid_top + 105],
            radius=6,
            fill=_SLATE_50,
            outline=_SLATE_200,
            width=1,
        )
        draw.text((bx + 14, grid_top + 22), metric.label, font=fonts.badge, fill=_SLATE_500)
        draw.text(
            (bx + 14, grid_top + 55),
            metric.value,
            font=fonts.card_title,
            fill=_RED_600 if metric.is_alert else _SLATE_900,
        )


def _draw_dashboard_preview_window(
    img: Image.Image,
    draw: ImageDraw.ImageDraw,
    fonts: _Fonts,
    col_x: int,
    col_w: int,
    top_y: int,
    bot_y: int,
    screenshot_file: Path,
) -> None:
    browser_h = bot_y - top_y
    draw.rounded_rectangle(
        [col_x, top_y, col_x + col_w, bot_y],
        radius=8,
        fill=_SLATE_900,
        outline=_SLATE_300,
        width=1,
    )

    bar_h = 42
    draw.rounded_rectangle([col_x, top_y, col_x + col_w, top_y + bar_h], radius=8, fill=_SLATE_800)
    draw.rectangle([col_x, top_y + bar_h - 8, col_x + col_w, top_y + bar_h], fill=_SLATE_800)

    for i, dot_col in enumerate(_CHROME_DOTS):
        dx = col_x + 20 + i * 18
        dy = top_y + bar_h // 2
        draw.ellipse([dx - 5, dy - 5, dx + 5, dy + 5], fill=dot_col)

    url_x = col_x + 84
    url_w = col_w - 104
    draw.rounded_rectangle(
        [url_x, top_y + 8, url_x + url_w, top_y + bar_h - 8],
        radius=4,
        fill=_SLATE_900,
        outline=_SLATE_700,
        width=1,
    )
    draw.text(
        (url_x + 14, top_y + bar_h // 2),
        "ui/alphagenome_dashboard.html  —  Interactive 6-Panel WebGL & Multi-Track Studio",
        font=fonts.mono,
        fill=_SLATE_400,
        anchor="lm",
    )

    content_w = col_w - 4
    visible_h = browser_h - bar_h - 18
    with Image.open(screenshot_file) as ui_img:
        scale = content_w / ui_img.width
        scaled_h = int(ui_img.height * scale)
        if scaled_h > visible_h:
            src_h = ui_img.height * (visible_h / scaled_h)
            ui_cropped = ui_img.resize(
                (content_w, visible_h), Image.Resampling.LANCZOS, box=(0, 0, ui_img.width, src_h)
            )
        else:
            ui_cropped = ui_img.resize((content_w, scaled_h), Image.Resampling.LANCZOS).crop(
                (0, 0, content_w, visible_h)
            )

    img.paste(ui_cropped, (col_x + 2, top_y + bar_h + 16))


def _draw_outputs_column(
    img: Image.Image,
    draw: ImageDraw.ImageDraw,
    fonts: _Fonts,
    col_x: int,
    col_w: int,
    top_y: int,
    bot_y: int,
    screenshot_file: Path,
) -> None:
    _draw_col_header(draw, fonts, col_x, top_y, col_w, "3. DATA OUTPUTS & INTERACTIVE UI DASHBOARD", "OUTPUT")
    summary_top = top_y + 48
    summary_h = 195
    _draw_executive_summary_card(draw, fonts, col_x, col_w, summary_top, summary_h)
    browser_top = summary_top + summary_h + 24
    _draw_dashboard_preview_window(img, draw, fonts, col_x, col_w, browser_top, bot_y, screenshot_file)


def generate_workflow_diagram(
    ui_screenshot_path: str | None = None,
    output_path: str | None = None,
) -> None:
    """Renders the clean 16:9 workflow diagram showing inputs, processing stages, and UI output."""
    screenshot_file = Path(ui_screenshot_path) if ui_screenshot_path else (REPO_ROOT / "assets" / "ui_screenshot.png")
    target_file = Path(output_path) if output_path else (REPO_ROOT / "assets" / "workflow_diagram.png")

    width, height = 2200, 1240
    img = Image.new("RGB", (width, height), _WHITE)
    draw = ImageDraw.Draw(img)
    fonts = _load_diagram_fonts()

    _draw_header(draw, fonts, width)

    top_y = 165
    bot_y = height - 45
    mid_y = (top_y + 48 + bot_y) // 2

    col1_x, col1_w = 55, 430
    arrow1_x, arrow1_w = col1_x + col1_w, 55
    col2_x, col2_w = arrow1_x + arrow1_w, 540
    arrow2_x, arrow2_w = col2_x + col2_w, 55
    col3_x = arrow2_x + arrow2_w
    col3_w = width - col3_x - 55

    _draw_inputs_column(draw, fonts, col1_x, col1_w, top_y, bot_y)
    _draw_right_arrow(draw, arrow1_x, arrow1_w, mid_y)
    _draw_workflow_column(draw, fonts, col2_x, col2_w, top_y, bot_y)
    _draw_right_arrow(draw, arrow2_x, arrow2_w, mid_y)
    _draw_outputs_column(img, draw, fonts, col3_x, col3_w, top_y, bot_y, screenshot_file)

    img.save(target_file, quality=95)


if __name__ == "__main__":
    generate_workflow_diagram()
