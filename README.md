Previous to the setup, please visit [uv installation documentation](https://docs.astral.sh/uv/getting-started/installation/) to set up uv and run the project.

## Setup

- Run `uv sync` from the terminal to install the dependencies and the correct python version.
- Go into `run.py` and set EMAIL = "your@email.com"

## Run

From the project root, run the following for:

- Single item run: `uv run python main.py ACGT... --organisms "Trichophyton rubrum" --output-dir my_output_dir/`
- For batch processing: `uv run python main.py --csv path_to_my.csv --output-dir my_output_dir/`

An additional, yet very important argument is `--hitlist_size`. It determines how many hits you aim to find in the search for each item. Pragmatically a `--hitlist_size 2000` is very sufficient and the hits available in the database already exhaust by mid 1000s. Please note that the default value is set to 5000, if your request takes too long I would suggest first running on a much smaller number i.e. 500, 1000, etc.

Please ensure that your input `.csv` file contains the following two columns `organisms`, and `sequence`.