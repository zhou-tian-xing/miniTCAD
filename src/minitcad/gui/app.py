"""Launch the desktop UI; automation options exercise the same window and worker."""
import argparse
import json
from pathlib import Path
import sys


def main(argv=None):
    parser = argparse.ArgumentParser(description="MiniTCAD desktop simulator")
    parser.add_argument("--config", help="YAML to load; otherwise choose one in the window")
    parser.add_argument("--out", help="Output root (each run creates a unique subdirectory)")
    parser.add_argument("--smoke-test", metavar="JSON", help="Construct a window, record Qt status and exit")
    parser.add_argument("--run", action="store_true", help="Start the loaded configuration")
    parser.add_argument("--quit-after-run", action="store_true", help="Exit after outputs finish")
    parser.add_argument("--result-json", help="Write an audit record outside the three-file directory")
    args = parser.parse_args(argv)
    if args.quit_after_run and not args.run:
        parser.error("--quit-after-run requires --run")
    if args.run and not args.config:
        parser.error("--run requires --config")
    try:
        from PySide6.QtCore import QTimer, qVersion
        from PySide6.QtWidgets import QApplication
        from .main_window import MainWindow
    except ImportError as exc:
        print(f"GUI dependencies unavailable: {exc}. Install minitcad[gui].", file=sys.stderr)
        return 2
    app = QApplication(sys.argv[:1])
    app.setApplicationName("MiniTCAD")
    window = MainWindow(output_root=args.out)
    if args.config:
        window.load_path(args.config)
    window.show()

    def write_json(path, payload):
        target = Path(path)
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(json.dumps(payload, indent=2), encoding="utf-8")

    if args.smoke_test:
        def smoke():
            write_json(args.smoke_test, {"visible": window.isVisible(), "qt": qVersion(),
                                        "state": window.state, "status": window.status.text()})
            window.close()
            app.exit(0)
        QTimer.singleShot(100, smoke)
    elif args.run:
        def start():
            window.start_simulation()
            if window.worker is None and args.quit_after_run:
                if args.result_json:
                    write_json(args.result_json, {"state": window.state,
                                                  "error": window.status.text(), "paths": []})
                app.exit(2)
        QTimer.singleShot(0, start)
        if args.quit_after_run or args.result_json:
            poll = QTimer(window)
            poll.setInterval(50)

            def finished():
                if window.worker is not None or window.state not in ("ACCEPTED", "REJECTED", "ERROR", "INVALID_CONFIG"):
                    return
                poll.stop()
                result = window.result
                if args.result_json:
                    from minitcad.simulation.diagnostics import fields_for_attempt
                    currents = []
                    if result:
                        for attempt in result.successful:
                            fields = fields_for_attempt(result.config, result.device, attempt)
                            currents.append(fields.terminal_current_A(result.config.area_cm2))
                    write_json(args.result_json, {
                        "state": window.state,
                        "decision": result.decision if result else None,
                        "failure_reason": result.failure_reason if result else window.status.text(),
                        "config_sha256": result.config_sha256 if result else None,
                        "biases_V": [a.bias_V for a in result.attempts] if result else [],
                        "statuses": [a.status for a in result.attempts] if result else [],
                        "currents_A": currents, "paths": list(window.paths), "error": window.error,
                    })
                if args.quit_after_run:
                    code = 2 if window.error or result is None else 0 if result.accepted else 1
                    window.close()
                    app.exit(code)
            poll.timeout.connect(finished)
            poll.start()
    return app.exec()


if __name__ == "__main__":
    raise SystemExit(main())
