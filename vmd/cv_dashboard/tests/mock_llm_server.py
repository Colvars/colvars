#!/usr/bin/env python3
"""Mock language model server for the Dashboard AI assistant tests.

Usage: mock_llm_server.py <port> <log_file>
With port 0, a free port is chosen. The port is printed on the first line of standard
output. Each request is appended to log_file as one line of JSON (method, path, headers,
body).

Endpoints (POST):
  /anth/...          Anthropic Messages response (with non-ASCII text)
  /vmd/...           Anthropic Messages response with a colvar for deca-alanine
  /fixme/...         Anthropic response with mistakes, corrected when the problems are sent
  /dryrun/...        Anthropic response with an unknown component, corrected after the error
  /placeholder/...   Anthropic response with a placeholder <<...>> in a selection
  /err/...           HTTP 401 with an Anthropic error object
  /slow/...          OpenAI response after 5 s (for timeouts and cancellation)
  /trunc/...         OpenAI response reporting only 10 input tokens (truncated input)
  /ctx/...           HTTP 400 with a llama.cpp context size error
  /ollama/api/chat   native Ollama response
  /ollama/api/show   native Ollama model information (context length 32768)
  anything else      OpenAI chat/completions response "hello"
Endpoints (GET):
  /bad/...           HTTP 400 with an error wrapped in an array (as Google Gemini does)
  /err/...           HTTP 401 with an Anthropic error object
  /slow/...          OpenAI model list after 1 s
  /anth/.../models   Anthropic model list
  /ollama/api/tags   native Ollama model list
  /empty/api/tags    native Ollama model list without models
  anything else      OpenAI model list
"""

import json
import sys
import time
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

VMD_COLVAR = '''colvar {
    name end_to_end
    distance {
        group1 {
            # auto-updating selection: "resid 1 and name CA"
            atomNumbers 1
        }
        group2 {
            # auto-updating selection: "resid 10 and name CA"
            atomNumbers 1
        }
    }
}
'''


class Handler(BaseHTTPRequestHandler):

    def log_message(self, *args):
        pass

    def log_request_data(self, body):
        with open(sys.argv[2], 'a') as f:
            f.write(json.dumps({'method': self.command, 'path': self.path,
                                'headers': dict(self.headers), 'body': body}) + '\n')

    def reply(self, code, data):
        raw = json.dumps(data).encode()
        try:
            self.send_response(code)
            self.send_header('Content-Type', 'application/json')
            self.send_header('Content-Length', str(len(raw)))
            self.end_headers()
            self.wfile.write(raw)
        except (BrokenPipeError, ConnectionResetError):
            pass  # client gave up (timeout or cancellation tests)

    def do_POST(self):
        body = json.loads(self.rfile.read(int(self.headers['Content-Length'])))
        self.log_request_data(body)
        p = self.path
        if p.startswith('/slow'):
            time.sleep(5)
        if p.startswith('/ctx'):
            self.reply(400, {'error': {'code': 400, 'type': 'exceed_context_size_error',
                                       'message': 'request (9000 tokens) exceeds the available '
                                                  'context size (4096 tokens), try increasing it',
                                       'n_prompt_tokens': 9000, 'n_ctx': 4096}})
        elif p.startswith('/err'):
            self.reply(401, {'type': 'error', 'error': {'type': 'authentication_error',
                                                        'message': 'invalid x-api-key'}})
        elif p.startswith('/anth'):
            self.reply(200, {'content': [
                {'type': 'thinking', 'thinking': ''},
                {'type': 'text', 'text': 'ok ```colvars\ncolvar {\n    name d\n}\n``` é'}],
                'stop_reason': 'end_turn', 'usage': {'input_tokens': 20}})
        elif p.startswith('/dryrun'):
            # An error that only Colvars detects (unknown component), then a correct reply
            last = body['messages'][-1]['content']
            cfg = VMD_COLVAR if 'loading the configuration as a' in last else \
                VMD_COLVAR.replace('distance {', 'distanze {')
            self.reply(200, {'content': [{'type': 'text', 'text': '```colvars\n' + cfg + '```\n'}],
                             'stop_reason': 'end_turn'})
        elif p.startswith('/placeholder'):
            cfg = VMD_COLVAR.replace('resid 10 and name CA', 'name CA and z > <<z of the reference plane>>')
            self.reply(200, {'content': [{'type': 'text', 'text':
                '```colvars\n' + cfg + '```\nGive the z position of the reference plane.'}],
                'stop_reason': 'end_turn'})
        elif p.startswith('/fixme'):
            # A mistaken configuration, then a correct one once the problems are sent back
            last = body['messages'][-1]['content']
            if '# Problems found by the Dashboard' in last:
                text = 'Corrected:\n```colvars\n' + VMD_COLVAR + '```\n'
            else:
                text = ('```colvars\n' + VMD_COLVAR.replace('resid 10 and name CA', 'resname LIG')
                        + 'bias {\n    name b\n    colvars end_to_end\n}\n```\n')
            self.reply(200, {'content': [{'type': 'text', 'text': text}],
                             'stop_reason': 'end_turn'})
        elif p.startswith('/vmd'):
            self.reply(200, {'content': [{'type': 'text', 'text':
                'Here is the colvar:\n```colvars\n' + VMD_COLVAR + '```\n'
                'Distance between the CA atoms of residues 1 and 10.'}],
                'stop_reason': 'end_turn'})
        elif p.startswith('/trunc'):
            self.reply(200, {'choices': [{'message': {'content': 'hello'}, 'finish_reason': 'stop'}],
                             'usage': {'prompt_tokens': 10}})
        elif p == '/ollama/api/show':
            self.reply(200, {'model_info': {'general.architecture': 'qwen2',
                                            'qwen2.context_length': 32768}})
        elif p == '/ollama/api/chat':
            self.reply(200, {'message': {'role': 'assistant', 'content': 'OK'}, 'done': True,
                             'done_reason': 'stop', 'prompt_eval_count': 20})
        else:
            self.reply(200, {'choices': [{'message': {'content': 'hello'}, 'finish_reason': 'stop'}],
                             'usage': {'prompt_tokens': 20}})

    def do_GET(self):
        self.log_request_data(None)
        p = self.path
        if p.startswith('/slow'):
            time.sleep(1)
        if p.startswith('/err'):
            self.reply(401, {'type': 'error', 'error': {'type': 'authentication_error',
                                                        'message': 'invalid x-api-key'}})
        elif p.startswith('/bad'):
            self.reply(400, [{'error': {'code': 400, 'message': 'Please pass a valid API key',
                                        'status': 'INVALID_ARGUMENT'}}])
        elif p.startswith('/anth'):
            self.reply(200, {'data': [{'id': 'claude-opus-5-5', 'type': 'model'},
                                      {'id': 'claude-sonnet-5-5', 'type': 'model'}],
                             'has_more': False})
        elif p == '/empty/api/tags':
            self.reply(200, {'models': []})
        elif p == '/ollama/api/tags':
            self.reply(200, {'models': [{'name': 'qwen2.5-coder:14b'}, {'name': 'llama3.1:8b'}]})
        else:
            self.reply(200, {'object': 'list', 'data': [{'id': 'model-b'}, {'id': 'models/model-a'}]})


server = ThreadingHTTPServer(('127.0.0.1', int(sys.argv[1])), Handler)
print(server.server_address[1], flush=True)
server.serve_forever()
