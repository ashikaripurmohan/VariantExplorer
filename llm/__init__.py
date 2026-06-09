"""LLM interpretation layer for Variant Explorer.

ADR 0006: the LLM parses the variant string, writes a cited plain-language
read-out, and returns a structured JSON object. Deterministic code in
validator.py gates the output before it reaches the human approval step.
"""
