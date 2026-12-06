"""Click through the whole wizard with NiceGUI's simulated user (real backend, MOCK solver).

Run by test_gui_wizard.py in its own process, because IMAT_HOME is read when common.py is imported.
Prints WIZARD OK on success; on failure prints what was expected and the page, and exits 1.
"""
import asyncio
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from nicegui.testing.user_interaction import UserInteraction  # noqa: E402
from nicegui.testing.user_simulation import user_simulation  # noqa: E402


async def wait(user, text: str, seconds: float = 60) -> None:
    end = time.time() + seconds
    while time.time() < end:
        try:
            await user.should_see(text, retries=1)
            return
        except AssertionError:
            await asyncio.sleep(0.5)
    print(f"NOT SEEN: {text}\n{str(user.current_layout)[-6000:]}", flush=True)
    raise SystemExit(1)


async def click(user, text: str, seconds: float = 60) -> None:
    """Wait until an element with this text is shown and enabled, then click it.

    A button can be rendered disabled first and enabled by the page refresh that follows the
    previous click; clicking it in between does nothing, so wait for the enabled state.
    """
    await wait(user, text, seconds)
    end = time.time() + seconds
    while time.time() < end:
        elements = user.find(text).elements
        if elements and all(getattr(element, "enabled", True) for element in elements):
            break
        await asyncio.sleep(0.2)
    else:
        print(f"NOT ENABLED: {text}\n{str(user.current_layout)[-6000:]}", flush=True)
        raise SystemExit(1)
    user.find(text).click()


async def wizard(user) -> None:
    import gui.app  # noqa: F401  (registers the pages)
    await user.open("/")
    await click(user, "Use demo data (4 control + 4 AD, synthetic)")
    await wait(user, "Sample IDs match the expression columns.")
    await click(user, "Continue to groups")
    await click(user, "Continue to solver")
    await wait(user, "Mock solver (testing only)")
    card = next(iter(user.find("Mock solver (testing only)").elements))
    while "choice" not in card.classes:  # the solver cards listen for clicks on the card itself
        card = card.parent_slot.parent
    UserInteraction(user, {card}, None).click()
    await click(user, "Continue to run")
    await click(user, "Start analysis")
    await click(user, "Add a target list", 600)  # the wizard moves to the results by itself
    await click(user, "Use demo target list")
    await wait(user, "sample-gene pairs in")
    user.find("Start zeroing analysis").click()
    await wait(user, "Target-zeroed results", 600)
    for page, text in (("/history", "Target-zeroed"), ("/examples", "Example results"),
                       ("/help", "What the tool does")):
        await user.open(page)
        await wait(user, text)


async def main() -> None:
    async with user_simulation(main_file=None) as user:
        await wizard(user)
    print("WIZARD OK", flush=True)


asyncio.run(main())
