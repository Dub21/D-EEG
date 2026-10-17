#!/usr/bin/env python3
"""Serveur local sans cache : python3 tools/serve.py [port]  (depuis la racine du depot).

Identique a `python3 -m http.server`, mais le navigateur ne garde pas de copie
des fichiers, donc une image ou un JSON regenere s'affiche tout de suite.
"""
import sys, http.server


class NoCache(http.server.SimpleHTTPRequestHandler):
    def end_headers(self):
        self.send_header("Cache-Control", "no-store")
        super().end_headers()


if __name__ == "__main__":
    port = int(sys.argv[1]) if len(sys.argv) > 1 else 8000
    http.server.test(NoCache, port=port)
