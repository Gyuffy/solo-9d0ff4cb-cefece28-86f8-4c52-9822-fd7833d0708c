.PHONY: install test run lint compose-up compose-down

install:
	python -m pip install -r requirements-dev.txt

test:
	python -m pytest -q

run:
	python -m uvicorn app.main:app --host 0.0.0.0 --port 8000

compose-up:
	docker compose up --build

compose-down:
	docker compose down
