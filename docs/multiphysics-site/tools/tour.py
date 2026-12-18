"""A narrated tour of a running SolidCraft: each scene is a picture of the window and the
sentence said over it. `make_tour_video.py` turns a finished tour into a video and a GIF.

    from control import Control
    from tour import Tour
    tour = Tour(Control(port=7979), "out/anode")
    tour.say("An empty design.")                      # a picture of the window as it is
    tour.click("multiphysics:tree:tree_sources", "The settings are under Sources.")
    tour.finish()                                     # writes out/anode/tour.json

A click makes two scenes: a short silent one with a ring where the click lands, then what it
opened, with the sentence. The window must be on screen and in front: it draws only on input.
"""
import json
import os
import time


class Tour:
    def __init__(self, app, folder, title="", settle=1.2):
        self.app, self.folder, self.settle = app, os.path.abspath(folder), settle
        os.makedirs(self.folder, exist_ok=True)
        self.scenes = []
        self.gif = []
        self.title = title

    def _picture(self):
        name = f"{len(self.scenes) + 1:03d}.png"
        # A move draws a frame of the window as it is now.
        self.app.call("ui.move", {"x": 6, "y": 6})
        time.sleep(0.3)
        self.app.call("ui.screenshot", {"path": os.path.join(self.folder, name)})
        return name

    def say(self, text, wait=None, gif=False):
        """A scene of the window as it is. `gif`: the scene is one of the tour's GIF."""
        time.sleep(self.settle if wait is None else wait)
        self.scenes.append({"image": self._picture(), "text": text, "gif": gif})

    def click(self, handle, text, wait=None, after=1.5, then=None):
        """A short silent scene with a ring on `handle`, the click, then a scene of what it
        opened, with `text`. `then` is called between the click and that scene."""
        time.sleep(self.settle if wait is None else wait)
        x, y = self.app.where(handle)
        self.scenes.append({"image": self._picture(), "text": "", "ring": [x, y], "gif": False})
        self.app.click(handle)
        if then:
            time.sleep(after)
            then()
            after = 0.8
        self.say(text, wait=after)

    def orbit(self, text, frames=16, pitch=0.5, wait=0.5):
        """A scene of the model, and a turn around it for the tour's GIF."""
        self.app.call("ui.camera", {"yaw": 0.6, "pitch": pitch, "fit": True})
        self.say(text)
        for n in range(frames):
            self.app.call("ui.camera", {"yaw": 0.6 + 6.283185 * n / frames, "pitch": pitch})
            time.sleep(wait)
            name = f"turn-{n:02d}.png"
            self.app.call("ui.move", {"x": 6, "y": 6})
            time.sleep(0.2)
            self.app.call("ui.screenshot", {"path": os.path.join(self.folder, name)})
            self.gif.append(name)

    def scroll(self, x, y, delta, wait=1.0):
        self.app.call("ui.scroll", {"x": x, "y": y, "delta": delta})
        time.sleep(wait)

    def finish(self):
        with open(os.path.join(self.folder, "tour.json"), "w", encoding="utf-8") as f:
            json.dump({"title": self.title, "scenes": self.scenes, "gif": self.gif}, f, ensure_ascii=False, indent=1)
        return self.folder
