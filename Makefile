CC = gcc
CFLAGS = -std=c99 -O3 -frounding-math -Wall -Wextra
LDFLAGS = -lm

all: robin_v8_deep_probe

robin_v8_deep_probe: robin_v8_deep_probe.c
	$(CC) $(CFLAGS) $< $(LDFLAGS) -o $@

zeros:
	python3 generate_zeros.py

run: robin_v8_deep_probe
	./robin_v8_deep_probe zeros.txt

clean:
	rm -f robin_v8_deep_probe zeros.txt
