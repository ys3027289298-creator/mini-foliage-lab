CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: snowmelt

snowmelt: src/snowmelt.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: snowmelt
	./snowmelt

clean:
	rm -f snowmelt
