"""Make a tutorial video from screen recordings of climate_demo.py: join the takes, speed up the
long waits, mark each click and burn the captions in.

    python3 make_demo_video.py plan.json out.mp4

plan.json lists the takes in order:

    {"crop": [1920, 1036, 0, 0], "scale": 1.5,
     "takes": [{"video": "raw.mkv", "recording_start": 1795901590.06, "script_start": 1795901592.09,
                "captions": "captions.srt", "clicks": "captions-clicks.json", "until": 262,
                "fast": [[120, 300, 12]]}]}

Times in a take are seconds of its script (`until`: where the take ends; `fast`: [from, to,
seconds it becomes]). `recording_start` and `script_start` are Unix times, from which the script's
times are found in the recording. Clicks are screen points, drawn at `scale` pixels per point.
"""
import json
import os
import re
import subprocess
import sys
import tempfile


def parse_srt(path):
    def secs(stamp):
        h, m, rest = stamp.split(":")
        s, ms = rest.split(",")
        return int(h) * 3600 + int(m) * 60 + int(s) + int(ms) / 1000

    out = []
    for block in re.split(r"\n\s*\n", open(path, encoding="utf-8").read().strip()):
        lines = block.splitlines()
        if len(lines) >= 3:
            a, b = [secs(x.strip()) for x in lines[1].split("-->")]
            out.append([a, b, "\n".join(lines[2:])])
    return out


def stamp(t):
    ms = int(round(max(t, 0) * 1000))
    return f"{ms // 3600000:02d}:{ms // 60000 % 60:02d}:{ms // 1000 % 60:02d},{ms % 1000:03d}"


def pieces(take):
    """The take's stretches of script time, each [from, to, length in the video]."""
    end = take["until"]
    marks, t = [], 0.0
    for a, b, length in sorted(take.get("fast", [])):
        if a > t:
            marks.append([t, a, a - t])
        marks.append([a, b, length])
        t = b
    if end > t:
        marks.append([t, end, end - t])
    return marks


def to_video(t, marks, base):
    """Script time `t` in the joined video, given the take's stretches and where it starts."""
    at = base
    for a, b, length in marks:
        if t <= b:
            return at + (min(max(t, a), b) - a) * length / (b - a)
        at += length
    return at


def main(plan_path, out):
    plan = json.load(open(plan_path))
    folder = os.path.dirname(os.path.abspath(plan_path))
    w, h, x, y = plan.get("crop", [1920, 1036, 0, 0])
    scale = plan.get("scale", 1.5)
    work = tempfile.mkdtemp(prefix="demo-video-")
    parts, captions, clicks, base = [], [], [], 0.0
    for n, take in enumerate(plan["takes"]):
        video = os.path.join(folder, take["video"])
        offset = take["script_start"] - take["recording_start"]
        marks = pieces(take)
        for k, (a, b, length) in enumerate(marks):
            part = os.path.join(work, f"{n:02d}-{k:02d}.mp4")
            speed = (b - a) / length
            subprocess.run(["ffmpeg", "-hide_banner", "-loglevel", "error", "-y", "-ss", f"{offset + a:.3f}",
                            "-t", f"{b - a:.3f}", "-i", video, "-an",
                            "-vf", f"crop={w}:{h}:{x}:{y},setpts=PTS/{speed:.6f},fps=15",
                            "-c:v", "libx264", "-preset", "veryfast", "-crf", "24", "-pix_fmt", "yuv420p", part], check=True)
            parts.append(part)
        for a, b, text in parse_srt(os.path.join(folder, take["captions"])):
            if a < take["until"]:
                captions.append([to_video(a, marks, base), to_video(min(b, take["until"]), marks, base), text])
        click_file = os.path.join(folder, take.get("clicks", ""))
        if take.get("clicks") and os.path.exists(click_file):
            for t, cx, cy in json.load(open(click_file)):
                if t < take["until"]:
                    clicks.append([to_video(t, marks, base), cx * scale - x, cy * scale - y])
        base += sum(length for _, _, length in marks)
    listing = os.path.join(work, "parts.txt")
    with open(listing, "w") as f:
        f.writelines(f"file '{p}'\n" for p in parts)
    joined = os.path.join(work, "joined.mp4")
    subprocess.run(["ffmpeg", "-hide_banner", "-loglevel", "error", "-y", "-f", "concat", "-safe", "0", "-i", listing,
                    "-c", "copy", joined], check=True)
    srt = os.path.join(work, "captions.srt")
    with open(srt, "w", encoding="utf-8") as f:
        for i, (a, b, text) in enumerate(captions, 1):
            f.write(f"{i}\n{stamp(a)} --> {stamp(b)}\n{text}\n\n")
    # A ring where each click lands, for 0.8 s.
    boxes = [f"drawbox=x={cx - 22:.0f}:y={cy - 22:.0f}:w=44:h=44:color=0xFFB000@0.95:t=4:enable='between(t,{t:.2f},{t + 0.8:.2f})'"
             for t, cx, cy in clicks]
    style = "FontName=DejaVu Sans,FontSize=13,PrimaryColour=&H00FFFFFF,BackColour=&H99000000,BorderStyle=3,Outline=6,MarginV=24"
    filters = boxes + [f"subtitles={srt}:force_style='{style}'"]
    subprocess.run(["ffmpeg", "-hide_banner", "-loglevel", "error", "-y", "-i", joined, "-vf", ",".join(filters),
                    "-c:v", "libx264", "-preset", "medium", "-crf", "23", "-pix_fmt", "yuv420p", "-movflags", "+faststart", out],
                   check=True)
    with open(os.path.splitext(out)[0] + ".srt", "w", encoding="utf-8") as f:
        f.write(open(srt, encoding="utf-8").read())
    print(f"{out}: {base:.0f} s, {len(captions)} captions, {len(clicks)} clicks")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    main(sys.argv[1], sys.argv[2])
