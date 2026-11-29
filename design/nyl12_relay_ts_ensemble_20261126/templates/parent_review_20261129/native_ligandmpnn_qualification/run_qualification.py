"""Run approved parser, native feature and sequence scoring controls only."""

import logging

import qualify
import model_controls
import full_forward


def main() -> None:
    """Qualify existing coordinates without generating a sequence."""
    qualify.main()
    model_controls.main()
    full_forward.main()


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
