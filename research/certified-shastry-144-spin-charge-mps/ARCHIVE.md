# Exact archive reconstruction

The six ordered ASCII armor files provide the durable exact witness retrieval path; the raw source object identity is recorded in AUDIT.md. Concatenate the six part files in lexical order, decode, and verify:

```sh
cat witness.tar.gz.b64.part0* | base64 -d > witness.tar.gz
sha256sum witness.tar.gz
# 925f8f01f4b21153083b65bf91f83075ed3eb95d5a80d46965042f3a9e371474
base64 -d author-receipt.tar.gz.b64 > author-receipt.tar.gz
base64 -d independent-audit.tar.gz.b64 > independent-audit.tar.gz
sha256sum author-receipt.tar.gz independent-audit.tar.gz
# 2a9b56b5feab813bb101f418e0a78161fd301f0427018b0041f5b0acd7959965
# a1dabe4fdc3dc3f370a7874fdfc1ea8ebb45960dbea47398052a528f66431fd6
```

The six-part author reconstruction was independently decoded and matched the exact frozen witness byte-for-byte. See README.md, AUTHOR_RECEIPT.md and AUDIT.md for separate numerical trial, exact energy, and entropy/ground-state scope. No public leaderboard submission asserted.
