CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: transmit

transmit: src/transmit.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: transmit
	./transmit

clean:
	rm -f transmit
