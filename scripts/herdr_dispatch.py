#!/usr/bin/env python3
"""Dispatch one backlog task at a time and monitor the local Herdr queue."""

import argparse
from datetime import datetime
import fcntl
import json
import os
from pathlib import Path
import re
import selectors
import subprocess
import time


ROOT = Path(__file__).resolve().parents[1]
BACKLOG = ROOT / "docs/DAILY_DEVELOPMENT_TASKS.md"
TASK = re.compile(r"^- \[([ xX])\] \*\*(W\d{2}D[1-4])\*\* (.+)$", re.M)
STATE_DIR = ROOT / "results/herdr-dispatch"
STATE = STATE_DIR / "state.json"
PAUSE = STATE_DIR / "pause"
DEFERRED = STATE_DIR / "deferred.json"
HEARTBEAT = STATE_DIR / "heartbeat.json"
LAST_ALERT = STATE_DIR / "last-alert"
LAST_CHECK = STATE_DIR / "last-check.txt"
AGENT = "mfem-dev"
MIN_REMAINING = 0


def log(message):
    print(f"{datetime.now().astimezone().isoformat(timespec='seconds')} {message}", flush=True)


def herdr(*args):
    result = subprocess.run(
        ["herdr", *args], cwd=ROOT, text=True, capture_output=True, timeout=15
    )
    if result.returncode:
        raise RuntimeError(result.stderr.strip() or result.stdout.strip())
    return json.loads(result.stdout)["result"]


def write_state(state):
    temporary = STATE.with_suffix(".tmp")
    temporary.write_text(json.dumps(state, indent=2) + "\n")
    temporary.replace(STATE)


def developer():
    return herdr("agent", "get", AGENT)["agent"]


def codex_allowance():
    """Read live account limits without starting a model turn."""
    messages = [
        {
            "id": 1,
            "method": "initialize",
            "params": {"clientInfo": {"name": "mfem-dispatch", "version": "0.1.0"}},
        },
        {"method": "initialized"},
        {"id": 2, "method": "account/rateLimits/read", "params": {}},
    ]
    with subprocess.Popen(
        ["codex", "app-server", "--listen", "stdio://"],
        cwd=ROOT, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
    ) as server, selectors.DefaultSelector() as selector:
        selector.register(server.stdout, selectors.EVENT_READ)
        buffer = b""
        deadline = time.monotonic() + 12

        def response(request_id):
            nonlocal buffer
            while time.monotonic() < deadline:
                while b"\n" in buffer:
                    line, buffer = buffer.split(b"\n", 1)
                    reply = json.loads(line)
                    if reply.get("id") == request_id:
                        if "error" in reply:
                            raise ValueError("Codex account usage request failed.")
                        return reply["result"]
                if not selector.select(max(0, deadline - time.monotonic())):
                    break
                chunk = os.read(server.stdout.fileno(), 65536)
                if not chunk:
                    break
                buffer += chunk
            raise TimeoutError("No Codex account usage response.")

        try:
            for message in messages:
                server.stdin.write((json.dumps(message) + "\n").encode())
                server.stdin.flush()
                if "id" in message:
                    result = response(message["id"])
            limits = result["rateLimits"]
            short = limits["primary"]
            weekly = limits["secondary"]
            if (short["windowDurationMins"], weekly["windowDurationMins"]) != (300, 10080):
                raise ValueError("Expected five-hour and weekly usage windows.")
            used = (short["usedPercent"], weekly["usedPercent"])
            if any(not 0 <= value <= 100 for value in used):
                raise ValueError("Invalid Codex usage percentage.")
            return tuple(100 - value for value in used)
        finally:
            server.kill()


def request_supervision(state, supervisor, task):
    if not supervisor:
        return ""
    if state.get("supervision_requested_at"):
        return " A supervisor review was requested."
    try:
        agent = herdr("agent", "get", supervisor)["agent"]
        if agent.get("cwd") != str(ROOT) or agent.get("agent_status") not in {"idle", "done"}:
            return " Waiting for the supervisor pane."
        remaining = codex_allowance()
    except (OSError, ValueError, KeyError, TypeError, RuntimeError, subprocess.SubprocessError):
        return " Waiting for the supervisor pane or a live Codex usage reading."
    if min(remaining) <= MIN_REMAINING:
        return f" Supervisor review is waiting for more than {MIN_REMAINING}% in both usage windows."
    prompt = (
        f"MFEM queue needs supervision for {task}. The user asked you to watch the Herdr "
        "agents and handle recoverable blockers. Read the developer pane, the latest backlog "
        "checkpoint and the related tests. Resolve the specific blocker within existing "
        "authorization. If a reviewed project-local CUDA acceptance check needs the host GPU, "
        "run it from your available host session and record the evidence. Mark acceptance "
        "only after the required check passes. Preserve in-flight changes and keep the "
        "normal dispatcher in charge of starting the next task. If an external decision "
        "is necessary, report the precise blocker and leave the task open."
    )
    state["supervision_requested_at"] = datetime.now().astimezone().isoformat()
    write_state(state)
    herdr("agent", "prompt", supervisor, prompt)
    return f" Sent to {supervisor}."


def dispatch(state, supervisor=None):
    if PAUSE.exists():
        return "Paused by the local pause file."
    backlog = BACKLOG.read_text()
    tasks = TASK.findall(backlog)
    if not tasks:
        return "Backlog task list is missing."
    completed = {task for checked, task, _ in tasks if checked != " "}
    deferred = json.loads(DEFERRED.read_text()) if DEFERRED.exists() else {}
    task_ids = {task for _, task, _ in tasks}
    if not isinstance(deferred, dict) or any(
        task not in task_ids or not isinstance(reason, str) or not reason.strip()
        for task, reason in deferred.items()
    ):
        return "Needs review: Deferred tasks file must map backlog task IDs to blocker descriptions."
    pending = state.get("pending")
    if pending and pending not in completed:
        status = developer().get("agent_status")
        if status == "working":
            return f"{pending} is running."
        if pending not in deferred:
            review = request_supervision(state, supervisor, pending) if pending in task_ids else ""
            return f"Needs review: {pending} is unchecked and {AGENT} is {status}.{review}"
    next_task = next(
        ((task, title) for checked, task, title in tasks if checked == " " and task not in deferred),
        None,
    )
    if next_task is None:
        remaining = [f"{task} ({deferred[task]})" for checked, task, _ in tasks if checked == " "]
        if remaining:
            return "Needs review: Only deferred tasks remain. " + "; ".join(remaining)
        return "All backlog tasks are checked. Review the release acceptance evidence."
    agent = developer()
    task, title = next_task
    if agent.get("cwd") != str(ROOT):
        return "Needs review: Developer pane is outside the project."
    if agent.get("agent_status") == "working":
        return f"{task} is queued. Waiting for {AGENT} to finish its current turn."
    if agent.get("agent_status") not in {"idle", "done"}:
        return "Needs review: Developer pane is blocked or unavailable."
    try:
        remaining = codex_allowance()
    except (OSError, ValueError, KeyError, TypeError, subprocess.SubprocessError):
        return f"{task} is queued. Waiting for a live reading of both Codex usage windows."
    usage = f"{remaining[0]:g}% five-hour, {remaining[1]:g}% weekly remaining"
    if min(remaining) <= MIN_REMAINING:
        return f"{task} is queued. Waiting for more than {MIN_REMAINING}% in both windows ({usage})."
    prompt = (
        f"Work on {task} only from docs/DAILY_DEVELOPMENT_TASKS.md. {title}\n"
        "Read prior checkpoints and preserve in-flight changes. Before starting use any "
        "available usage indicators. If usage is exhausted or the task is blocked, leave "
        "the checkbox unchecked and record the exact blocker. Implement the smallest "
        "reviewable change, run the listed acceptance check and update only this "
        "task's checkbox and dated checkpoint when supported by the evidence. "
        "Stop at the checkpoint. Preserve unrelated changes. Do not publish, incur "
        "charges, change system settings or approve an arbitrary prompt."
    )
    # Record the attempt first. A delivery timeout can still mean the prompt arrived.
    state = {"pending": task, "dispatched_at": datetime.now().astimezone().isoformat()}
    write_state(state)
    herdr("agent", "prompt", AGENT, prompt)
    return f"Submitted {task} to {AGENT} ({usage})."


def write_heartbeat(message):
    temporary = HEARTBEAT.with_suffix(".tmp")
    temporary.write_text(json.dumps({"time": time.time(), "status": message}) + "\n")
    temporary.replace(HEARTBEAT)


def watchdog():
    try:
        heartbeat = json.loads(HEARTBEAT.read_text())
        if time.time() - heartbeat["time"] > 5 * 60:
            message = "Needs review: The Herdr MFEM dispatcher heartbeat is stale."
        else:
            message = heartbeat["status"]
    except (OSError, ValueError, KeyError):
        message = "Needs review: The Herdr MFEM dispatcher has no readable heartbeat."
    if PAUSE.exists():
        message = "Paused by the local pause file."
    log(message)
    checked_at = datetime.now().astimezone().isoformat(timespec="seconds")
    temporary = LAST_CHECK.with_suffix(".tmp")
    temporary.write_text(f"{checked_at} {message}\n")
    temporary.replace(LAST_CHECK)
    previous = LAST_ALERT.read_text() if LAST_ALERT.exists() else ""
    if message.startswith("Needs review:") and previous != message:
        sent = subprocess.run(
            ["/usr/bin/notify-send", "MFEM development", message],
            check=False, capture_output=True, text=True, timeout=10,
        )
        if sent.returncode != 0:
            log(f"Desktop notification unavailable. {sent.stderr.strip()}")
            return
        LAST_ALERT.write_text(message)
    elif not message.startswith("Needs review:") and previous:
        LAST_ALERT.unlink()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--adopt", metavar="TASK", help="Register a task already started today")
    parser.add_argument("--watchdog", action="store_true", help="Check local queue health once")
    parser.add_argument("--supervisor", help="Herdr agent name for stalled-task review")
    args = parser.parse_args()
    if args.watchdog:
        STATE_DIR.mkdir(parents=True, exist_ok=True)
        watchdog()
        return
    if os.environ.get("HERDR_ENV") != "1":
        parser.error("Run inside this project's Herdr session.")
    STATE_DIR.mkdir(parents=True, exist_ok=True)
    with (STATE_DIR / "lock").open("a") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            parser.exit(1, "A dispatcher is already running.\n")
        if args.adopt:
            if STATE.exists() or args.adopt not in {task for _, task, _ in TASK.findall(BACKLOG.read_text())}:
                parser.error("Adoption requires a known task and a new dispatcher state.")
            now = datetime.now().astimezone().isoformat()
            write_state({"pending": args.adopt, "dispatched_at": now})
        last = None
        while True:
            try:
                state = json.loads(STATE.read_text()) if STATE.exists() else {}
                message = dispatch(state, args.supervisor)
            except (OSError, ValueError, RuntimeError, subprocess.SubprocessError) as error:
                message = f"Needs review: Herdr check or dispatch failed. {error}"
            write_heartbeat(message)
            if message != last:
                log(message)
                last = message
            waiting_for_usage = "Waiting for more than" in message or "Waiting for a live reading" in message
            delay = 240 if waiting_for_usage else 60
            time.sleep(delay)


if __name__ == "__main__":
    main()
