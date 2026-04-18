import requests

urls = [
    "https://rest.kegg.jp/get/hsa:124",
    "http://rest.kegg.jp/get/hsa:124",
]

for url in urls:
    for headers in [{}, {"User-Agent": "Mozilla/5.0"}, {"User-Agent": "kegg-client"}]:
        try:
            r = requests.get(url, headers=headers, timeout=(2, 5))
            print("url", url, "headers", headers.get("User-Agent", "<none>"), "status", r.status_code)
            print((r.text or "")[:120])
        except Exception as e:
            print("url", url, "headers", headers.get("User-Agent", "<none>"), "error", repr(e))
