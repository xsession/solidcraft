"""Make a narrated video, its captions and a GIF from a tour (`tour.py`).

    python3 make_tour_video.py TOUR_FOLDER OUT.mp4 [--gif OUT.gif] [--width 1280]

The voice is Piper's (https://github.com/rhasspy/piper), a text-to-speech program that runs on
this machine: set `PIPER_VOICE` to a voice's `.onnx` file, and `PIPER` to the program if it is
not `piper` on the PATH. Without `PIPER_VOICE` the video is silent and each scene stays as long
as its sentence takes to read. Captions go beside the video as `OUT.vtt`. Needs ffmpeg and Pillow.
"""
import argparse
import json
import os
import shlex
import subprocess
import tempfile

from PIL import Image, ImageDraw

RING = (255, 196, 0)


def run(command, text=None):
    done = subprocess.run(command, input=text, capture_output=True, text=True)
    if done.returncode != 0:
        raise SystemExit(f"{command[0]} failed: {done.stderr[-800:]}")
    return done.stdout


def seconds_of(wav):
    out = run(["ffprobe", "-v", "error", "-show_entries", "format=duration", "-of", "csv=p=0", wav])
    return float(out.strip())


def speak(text, wav):
    """Piper's reading of `text` as `wav`; False without a voice."""
    voice = os.environ.get("PIPER_VOICE")
    if not voice:
        return False
    piper = shlex.split(os.environ.get("PIPER", "piper"))
    run(piper + ["--model", voice, "--output_file", wav], text=text)
    return True


def frame(scene, folder, width, out):
    """The scene's picture at the video's width, with its click ringed."""
    image = Image.open(os.path.join(folder, scene["image"])).convert("RGB")
    ring = scene.get("ring")
    if ring:
        draw = ImageDraw.Draw(image)
        x, y = ring
        for radius, line in ((26, 5), (38, 2)):
            draw.ellipse([x - radius, y - radius, x + radius, y + radius], outline=RING, width=line)
    height = round(image.height * width / image.width / 2) * 2
    image.resize((width, height), Image.LANCZOS).save(out)
    return height


def stamp(t):
    ms = int(round(t * 1000))
    return f"{ms // 3600000:02d}:{ms // 60000 % 60:02d}:{ms // 1000 % 60:02d}.{ms % 1000:03d}"


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("folder")
    parser.add_argument("out")
    parser.add_argument("--gif")
    parser.add_argument("--width", type=int, default=1280)
    parser.add_argument("--gif-width", type=int, default=800)
    args = parser.parse_args()
    tour = json.load(open(os.path.join(args.folder, "tour.json"), encoding="utf-8"))
    work = tempfile.mkdtemp(prefix="tour-video-")
    parts, captions, now, spoken = [], [], 0.0, False
    for n, scene in enumerate(tour["scenes"]):
        picture, wav, part = (os.path.join(work, f"{n:03d}.{ext}") for ext in ("png", "wav", "mp4"))
        frame(scene, args.folder, args.width, picture)
        if not scene["text"]:
            # A click's ring: shown briefly, in silence.
            length = 1.2
            sound = ["-f", "lavfi", "-i", "anullsrc=r=22050:cl=mono"]
        elif speak(scene["text"], wav):
            spoken = True
            length = seconds_of(wav) + 0.6
            sound = ["-i", wav]
        else:
            # About 2.6 words a second, and time to look.
            length = max(2.5, len(scene["text"].split()) / 2.6 + 1.0)
            sound = ["-f", "lavfi", "-i", "anullsrc=r=22050:cl=mono"]
        run(["ffmpeg", "-y", "-v", "error", "-loop", "1", "-framerate", "10", "-i", picture, *sound, "-t", f"{length:.3f}",
             "-af", "volume=0.7,apad",  # Piper reads up to full scale: leave room
             "-c:v", "libx264", "-tune", "stillimage", "-pix_fmt", "yuv420p", "-crf", "24",
             "-c:a", "aac", "-b:a", "64k", "-ar", "22050", "-ac", "1", "-shortest", part])
        if scene["text"]:
            captions.append((now, now + length - 0.2, scene["text"]))
        now += length
        parts.append(part)
    listing = os.path.join(work, "parts.txt")
    with open(listing, "w") as f:
        f.writelines(f"file '{p}'\n" for p in parts)
    run(["ffmpeg", "-y", "-v", "error", "-f", "concat", "-safe", "0", "-i", listing, "-c", "copy", "-movflags", "+faststart", args.out])
    with open(os.path.splitext(args.out)[0] + ".vtt", "w", encoding="utf-8") as f:
        f.write("WEBVTT\n\n")
        for a, b, text in captions:
            f.write(f"{stamp(a)} --> {stamp(b)}\n{text}\n\n")
    if args.gif:
        # The tour's turn around the model, or else its marked scenes, or else all of them.
        chosen = [{"image": name} for name in tour.get("gif", [])] or [s for s in tour["scenes"] if s.get("gif")] or tour["scenes"]
        frames = []
        for scene in chosen:
            picture = os.path.join(work, "gif.png")
            frame(scene, args.folder, args.gif_width, picture)
            frames.append(Image.open(picture).convert("P", palette=Image.ADAPTIVE, colors=128))
        pause = 250 if tour.get("gif") else 1800
        frames[0].save(args.gif, save_all=True, append_images=frames[1:], duration=pause, loop=0, optimize=True)
    print(f"{args.out}: {now:.0f} s, {len(parts)} scenes, {'narrated' if spoken else 'silent'}")


if __name__ == "__main__":
    main()
