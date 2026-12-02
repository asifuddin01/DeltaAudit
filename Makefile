# One-command contract (BUILD_GUIDE Part G).
RUN := uv run

.NOTPARALLEL:

.PHONY: env info test lint data verify baselines train evaluate stats sensitivity exploratory report all tiny colab-bundle

env:
	uv sync --frozen

info:
	$(RUN) deltaaudit info

test:
	$(RUN) pytest -q

lint:
	$(RUN) ruff check . && $(RUN) black --check .

data:
	$(RUN) deltaaudit download --all
	$(RUN) deltaaudit verify
	$(RUN) deltaaudit card --all
	$(RUN) deltaaudit preprocess --all
	$(RUN) deltaaudit describe --all
	$(RUN) deltaaudit split --all
	$(RUN) deltaaudit go-graph --all
	$(RUN) deltaaudit verify

verify:
	$(RUN) deltaaudit verify

baselines: verify
	$(RUN) deltaaudit baselines

train: verify
	$(RUN) deltaaudit train

evaluate:
	$(RUN) deltaaudit evaluate

stats:
	$(RUN) deltaaudit stats

sensitivity: verify
	$(RUN) deltaaudit hvg-panels
	$(RUN) deltaaudit sensitivity

exploratory: verify
	$(RUN) deltaaudit longcap

report:
	$(RUN) deltaaudit report

all: data baselines train evaluate stats sensitivity exploratory report

tiny:
	$(RUN) pytest -q tests/test_audit.py

# Code at HEAD + processed data, for a GPU machine (only needed if the grid projects over 3 h).
colab-bundle:
	git archive --format=zip -o colab_bundle.zip HEAD
	zip -qr colab_bundle.zip data/processed
