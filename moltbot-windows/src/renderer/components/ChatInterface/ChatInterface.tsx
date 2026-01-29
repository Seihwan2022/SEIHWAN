import React, { useState, useRef, useEffect } from 'react';
import { useAppStore } from '../../store/appStore';
import { queryLLM } from '../../services/api';
import {
  Send,
  Loader2,
  Bot,
  User,
  Sparkles,
  Copy,
  Check,
  Trash2,
  Plus,
  MessageSquare,
  AlertCircle,
} from 'lucide-react';
import { clsx } from 'clsx';
import { v4 as uuidv4 } from 'uuid';
import type { ChatMessage, ChatSession } from '@shared/types';

export const ChatInterface: React.FC = () => {
  const {
    chatSessions,
    currentChatSession,
    setCurrentChatSession,
    addChatSession,
    updateChatSession,
    removeChatSession,
    currentMolecule,
    settings,
    addToast,
  } = useAppStore();

  const [input, setInput] = useState('');
  const [isLoading, setIsLoading] = useState(false);
  const [copiedId, setCopiedId] = useState<string | null>(null);
  const messagesEndRef = useRef<HTMLDivElement>(null);
  const inputRef = useRef<HTMLTextAreaElement>(null);

  const currentSession = chatSessions.find((s) => s.id === currentChatSession);

  const scrollToBottom = () => {
    messagesEndRef.current?.scrollIntoView({ behavior: 'smooth' });
  };

  useEffect(() => {
    scrollToBottom();
  }, [currentSession?.messages]);

  const createNewSession = () => {
    const newSession: ChatSession = {
      id: uuidv4(),
      title: 'New Chat',
      messages: [],
      created_at: new Date().toISOString(),
      updated_at: new Date().toISOString(),
    };
    addChatSession(newSession);
    setCurrentChatSession(newSession.id);
  };

  const handleSubmit = async (e: React.FormEvent) => {
    e.preventDefault();
    if (!input.trim() || isLoading) return;

    if (!settings.apiKeys.anthropic) {
      addToast({
        type: 'error',
        message: 'Please configure your Anthropic API key in Settings',
      });
      return;
    }

    // Create session if none exists
    let sessionId = currentChatSession;
    if (!sessionId) {
      const newSession: ChatSession = {
        id: uuidv4(),
        title: input.slice(0, 50) + (input.length > 50 ? '...' : ''),
        messages: [],
        created_at: new Date().toISOString(),
        updated_at: new Date().toISOString(),
      };
      addChatSession(newSession);
      setCurrentChatSession(newSession.id);
      sessionId = newSession.id;
    }

    const userMessage: ChatMessage = {
      id: uuidv4(),
      role: 'user',
      content: input,
      timestamp: new Date().toISOString(),
      molecule_context: currentMolecule?.smiles,
    };

    // Update session with user message
    const session = chatSessions.find((s) => s.id === sessionId);
    if (session) {
      updateChatSession(sessionId, {
        messages: [...session.messages, userMessage],
        updated_at: new Date().toISOString(),
        title:
          session.messages.length === 0
            ? input.slice(0, 50) + (input.length > 50 ? '...' : '')
            : session.title,
      });
    }

    setInput('');
    setIsLoading(true);

    try {
      const response = await queryLLM(input, {
        smiles: currentMolecule?.smiles,
        history: session?.messages.slice(-10).map((m) => ({
          role: m.role,
          content: m.content,
        })),
      });

      if (response.success && response.data) {
        const assistantMessage: ChatMessage = {
          id: uuidv4(),
          role: 'assistant',
          content: response.data.response,
          timestamp: new Date().toISOString(),
          references: response.data.references,
        };

        const updatedSession = chatSessions.find((s) => s.id === sessionId);
        if (updatedSession) {
          updateChatSession(sessionId, {
            messages: [...updatedSession.messages, assistantMessage],
            updated_at: new Date().toISOString(),
          });
        }
      } else {
        addToast({ type: 'error', message: response.error || 'Failed to get response' });
      }
    } catch (error) {
      addToast({ type: 'error', message: 'Failed to communicate with AI assistant' });
    } finally {
      setIsLoading(false);
    }
  };

  const copyMessage = async (id: string, content: string) => {
    await navigator.clipboard.writeText(content);
    setCopiedId(id);
    setTimeout(() => setCopiedId(null), 2000);
  };

  const handleKeyDown = (e: React.KeyboardEvent) => {
    if (e.key === 'Enter' && !e.shiftKey) {
      e.preventDefault();
      handleSubmit(e);
    }
  };

  const suggestedQuestions = [
    'What are the key properties of this molecule?',
    'Is this compound drug-like?',
    'What are potential side effects?',
    'Suggest modifications to improve bioavailability',
    'Compare this to similar known drugs',
  ];

  return (
    <div className="flex h-full gap-4">
      {/* Sidebar - Chat Sessions */}
      <div className="w-64 flex-shrink-0 flex flex-col">
        <button
          onClick={createNewSession}
          className="btn btn-primary w-full mb-4"
        >
          <Plus size={16} />
          New Chat
        </button>

        <div className="flex-1 overflow-y-auto space-y-1">
          {chatSessions.map((session) => (
            <button
              key={session.id}
              onClick={() => setCurrentChatSession(session.id)}
              className={clsx(
                'w-full px-3 py-2 rounded-lg text-left group flex items-center gap-2 transition-colors',
                currentChatSession === session.id
                  ? 'bg-primary-600/20 text-primary-400'
                  : 'hover:bg-dark-800 text-dark-300'
              )}
            >
              <MessageSquare size={14} className="flex-shrink-0" />
              <span className="flex-1 truncate text-sm">{session.title}</span>
              <button
                onClick={(e) => {
                  e.stopPropagation();
                  removeChatSession(session.id);
                }}
                className="opacity-0 group-hover:opacity-100 p-1 hover:bg-dark-700 rounded"
              >
                <Trash2 size={12} />
              </button>
            </button>
          ))}
        </div>

        {chatSessions.length === 0 && (
          <div className="text-center text-dark-500 text-sm py-8">
            <p>No chat history</p>
          </div>
        )}
      </div>

      {/* Main Chat Area */}
      <div className="flex-1 flex flex-col card overflow-hidden">
        {/* Messages */}
        <div className="flex-1 overflow-y-auto p-4 space-y-4">
          {!currentSession?.messages.length && (
            <div className="h-full flex flex-col items-center justify-center text-dark-400">
              <Bot size={48} className="mb-4 text-primary-500" />
              <h2 className="text-xl font-semibold text-dark-200 mb-2">
                AI Molecular Assistant
              </h2>
              <p className="text-center max-w-md mb-6">
                Ask questions about molecular properties, drug interactions,
                ADMET predictions, and get AI-powered insights.
              </p>

              {/* Molecule Context */}
              {currentMolecule && (
                <div className="mb-4 px-4 py-2 bg-primary-500/10 rounded-lg border border-primary-500/30 text-sm">
                  <span className="text-primary-400">Context: </span>
                  <span className="font-mono">
                    {currentMolecule.name || currentMolecule.smiles.slice(0, 30) + '...'}
                  </span>
                </div>
              )}

              {/* Suggested Questions */}
              <div className="flex flex-wrap gap-2 justify-center max-w-xl">
                {suggestedQuestions.map((q, i) => (
                  <button
                    key={i}
                    onClick={() => setInput(q)}
                    className="px-3 py-1.5 text-sm bg-dark-800 hover:bg-dark-700 rounded-lg text-dark-300 transition-colors"
                  >
                    {q}
                  </button>
                ))}
              </div>
            </div>
          )}

          {currentSession?.messages.map((message) => (
            <div
              key={message.id}
              className={clsx(
                'flex gap-3',
                message.role === 'user' ? 'justify-end' : 'justify-start'
              )}
            >
              {message.role === 'assistant' && (
                <div className="w-8 h-8 rounded-full bg-primary-600 flex items-center justify-center flex-shrink-0">
                  <Bot size={16} />
                </div>
              )}

              <div
                className={clsx(
                  'group relative max-w-[80%]',
                  message.role === 'user' ? 'chat-bubble-user' : 'chat-bubble-assistant'
                )}
              >
                <div className="whitespace-pre-wrap">{message.content}</div>

                {message.molecule_context && message.role === 'user' && (
                  <div className="mt-2 text-xs opacity-70 border-t border-white/20 pt-2">
                    Context: {message.molecule_context.slice(0, 30)}...
                  </div>
                )}

                {message.references && message.references.length > 0 && (
                  <div className="mt-2 pt-2 border-t border-dark-600 text-xs text-dark-400">
                    <span className="font-medium">References:</span>
                    <ul className="mt-1 space-y-0.5">
                      {message.references.map((ref, i) => (
                        <li key={i}>{ref}</li>
                      ))}
                    </ul>
                  </div>
                )}

                <button
                  onClick={() => copyMessage(message.id, message.content)}
                  className={clsx(
                    'absolute -right-8 top-0 p-1 rounded opacity-0 group-hover:opacity-100 transition-opacity',
                    message.role === 'user'
                      ? 'hover:bg-white/10'
                      : 'hover:bg-dark-600'
                  )}
                >
                  {copiedId === message.id ? (
                    <Check size={14} className="text-green-400" />
                  ) : (
                    <Copy size={14} />
                  )}
                </button>
              </div>

              {message.role === 'user' && (
                <div className="w-8 h-8 rounded-full bg-dark-600 flex items-center justify-center flex-shrink-0">
                  <User size={16} />
                </div>
              )}
            </div>
          ))}

          {isLoading && (
            <div className="flex gap-3">
              <div className="w-8 h-8 rounded-full bg-primary-600 flex items-center justify-center">
                <Bot size={16} />
              </div>
              <div className="chat-bubble-assistant">
                <div className="flex items-center gap-2">
                  <Loader2 size={16} className="animate-spin" />
                  <span>Thinking...</span>
                </div>
              </div>
            </div>
          )}

          <div ref={messagesEndRef} />
        </div>

        {/* API Key Warning */}
        {!settings.apiKeys.anthropic && (
          <div className="mx-4 mb-2 px-4 py-2 bg-yellow-500/10 border border-yellow-500/30 rounded-lg flex items-center gap-2 text-yellow-400 text-sm">
            <AlertCircle size={16} />
            <span>Please configure your Anthropic API key in Settings to use the AI assistant.</span>
          </div>
        )}

        {/* Input */}
        <form onSubmit={handleSubmit} className="p-4 border-t border-dark-700">
          <div className="flex gap-2">
            <div className="flex-1 relative">
              <textarea
                ref={inputRef}
                value={input}
                onChange={(e) => setInput(e.target.value)}
                onKeyDown={handleKeyDown}
                placeholder={
                  currentMolecule
                    ? `Ask about ${currentMolecule.name || 'this molecule'}...`
                    : 'Ask a question about molecular analysis...'
                }
                className="input min-h-[44px] max-h-32 resize-none pr-12"
                rows={1}
                disabled={isLoading}
              />
              <button
                type="submit"
                disabled={!input.trim() || isLoading}
                className="absolute right-2 bottom-2 p-2 bg-primary-600 hover:bg-primary-500 disabled:bg-dark-700 disabled:text-dark-500 rounded-lg transition-colors"
              >
                {isLoading ? (
                  <Loader2 size={18} className="animate-spin" />
                ) : (
                  <Send size={18} />
                )}
              </button>
            </div>
          </div>
          <p className="text-xs text-dark-500 mt-2">
            Press Enter to send, Shift+Enter for new line
          </p>
        </form>
      </div>
    </div>
  );
};
