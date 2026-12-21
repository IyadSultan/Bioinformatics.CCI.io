"""Make the spoken version of every prompt (the Listen buttons) with Kokoro.

tools/prompt_speech.json maps the hash of each prompt's text to what the voice says
(paths, function names and DNA strings are put into words). Audio: assets/prompts/<hash>.mp3.
After adding or editing a prompt: run this script; it lists prompts with no spoken text,
add those to the JSON and run it again. A prompt without audio simply shows no button.

Usage: python3 tools/prompt_audio.py        (needs: npx hyperframes, ffmpeg)
"""
import glob, json, os, re, shutil, subprocess, tempfile
from concurrent.futures import ThreadPoolExecutor

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = f"{ROOT}/assets/prompts"
SPEECH = f"{ROOT}/tools/prompt_speech.json"
VOICE, SPEED = "af_heart", "0.92"
ENV = dict(os.environ, HYPERFRAMES_PYTHON=os.path.expanduser("~/.cache/hyperframes/pyenv/bin/python"))


def key(text):
    """32-bit FNV-1a over the text with whitespace collapsed. Same function in assets/js/course.js."""
    h = 0x811C9DC5
    for ch in re.sub(r"\s+", " ", text).strip():
        h = ((h ^ ord(ch)) * 0x01000193) & 0xFFFFFFFF
    return f"{h:08x}"


def prompts():
    for f in sorted(glob.glob(f"{ROOT}/session-*.md")):
        for t in re.findall(r'<div class="bx-prompt" markdown="1">.*?```text\n(.*?)\n```', open(f).read(), re.S):
            yield os.path.basename(f), t


def make(k):
    mp3 = f"{OUT}/{k}.mp3"
    if os.path.exists(mp3):
        return
    with tempfile.TemporaryDirectory() as d:
        open(f"{d}/t.txt", "w").write(SAY[k] + "\n")
        subprocess.run(["npx", "hyperframes", "tts", f"{d}/t.txt", "-o", f"{d}/t.wav", "--voice", VOICE,
                        "--speed", SPEED, "--json"], check=True, env=ENV, cwd=d, stdout=subprocess.DEVNULL)
        subprocess.run(["ffmpeg", "-v", "error", "-y", "-i", f"{d}/t.wav", "-af", "loudnorm=I=-16:TP=-1.5",
                        "-ar", "24000", "-ac", "1", "-b:a", "48k", f"{d}/t.mp3"], check=True)
        shutil.move(f"{d}/t.mp3", mp3)               # only finished files reach assets/
    print("made", k)


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    SAY, live = json.load(open(SPEECH)), []
    for page, text in prompts():
        if key(text) in SAY:
            live.append(key(text))
        else:
            print(f"NO SPOKEN TEXT {key(text)} {page}: {text[:70]}")
    with ThreadPoolExecutor(3) as pool:              # three voices at a time
        list(pool.map(make, live))
    json.dump(sorted(set(live)), open(f"{OUT}/index.json", "w"))
    print(len(live), "prompts with audio")
