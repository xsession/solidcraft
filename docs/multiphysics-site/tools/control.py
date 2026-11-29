"""A small client for SolidCraft's control channel (docs/control-protocol.md).

    from control import Control
    app = Control(port=7979)                       # token from the launch token file
    app.call("ui.inspect")
    app.click("multiphysics:model_heat")           # a published handle, as a person clicks it
    app.type_into("multiphysics:model_breeze", "0.1")

The window must be on screen: clicks and typing are real pointer and keyboard input.
"""
import json
import os
import socket
import time


class Control:
    def __init__(self, port=7979, token=None, timeout=900):
        if token is None:
            token = os.environ.get("SOLIDCRAFT_CONTROL_TOKEN")
        if token is None:
            path = os.path.expanduser(f"~/.local/share/solidcraft/control/{port}.token")
            with open(path) as f:
                token = f.read().strip()
        self.sock = socket.create_connection(("127.0.0.1", port), timeout=timeout)
        self.reader = self.sock.makefile("r")
        self.token = token
        self.counter = 0

    def call(self, method, params=None, check=True):
        self.counter += 1
        request = {"id": self.counter, "method": method, "params": params or {}}
        if self.counter == 1:
            request["token"] = self.token
        self.sock.sendall((json.dumps(request) + "\n").encode())
        reply = json.loads(self.reader.readline())
        if check and not reply.get("ok", False):
            raise RuntimeError(f"{method} failed: {json.dumps(reply)[:800]}")
        return reply.get("result")

    def run(self, command, params=None):
        """An engine command; with the agent cursor on, the pointer glides to its button first."""
        return self.call("engine.execute", {"command": command, "params": params or {}})

    def handles(self, prefix="", fresh=True):
        """The controls drawn in the last frame. The window draws only on input, so with
        `fresh` the pointer is parked in a corner first to draw a frame of the window as it is."""
        if fresh:
            # A move off the controls draws a frame; the agent cursor glides there, so keep it
            # short: a step beside the bottom-left corner of the window.
            self.call("ui.move", {"x": 4, "y": 684})
            time.sleep(0.15)
        return {h["name"]: (h["x"], h["y"]) for h in self.call("ui.handles", {"prefix": prefix})}

    def where(self, name, wait=20.0):
        """The screen point of a published handle, waiting for it to be drawn."""
        end = time.time() + wait
        while True:
            found = self.handles(name).get(name)
            if found:
                return found
            if time.time() > end:
                raise RuntimeError(f"no handle {name} on screen")
            time.sleep(0.25)

    def click(self, name, wait=20.0, pause=0.1, **kw):
        """Click a control. `pause` is how long the pointer rests on it first: long enough for
        the agent cursor's glide, short enough that no tooltip opens over it."""
        x, y = self.where(name, wait)
        self.call("ui.move", {"x": x, "y": y})
        time.sleep(pause)
        # A second, tiny move draws a frame with the pointer over the control: the window only
        # redraws on input, and a press on a control it has not yet seen hovered is lost.
        self.call("ui.move", {"x": x + 0.5, "y": y})
        time.sleep(0.25)
        return self.call("ui.click", dict({"x": x + 0.5, "y": y}, **kw))

    def type_into(self, name, text):
        """Click a text field, select what it holds and type over it."""
        self.click(name)
        time.sleep(0.2)
        self.call("ui.key", {"key": "A", "ctrl": True})
        for ch in str(text):
            self.call("ui.text", {"text": ch})
            time.sleep(0.06)
